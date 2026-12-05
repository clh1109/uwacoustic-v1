function [cfoFineHz, infoFine] = compCfoSync(baseband, Fs, cfg)
%COMPCFOSYNC 接收端 CFO 精估计（RRC 匹配 + m 序列二维搜索 + 补零 FFT）
%   [cfoFineHz, infoFine] = COMPCFOSYNC(baseband, Fs, cfg)
%
%   MODIFIED: 原实现按固定索引抽取 1023 个 m 序列符号，宽带多普勒下
%   时间伸缩会使索引错位 5~18 个符号，去调制序列完全失相关，FFT 峰值
%   变成随机值。本版按信道 y[k]=x(alpha*k) 的口径实现：
%     1) 先做 RRC 匹配滤波（conv 'same' 已对齐，不再额外加 tapHalf）；
%     2) 对每个候选 alpha，按 p_tx/alpha 计算 m 序列符号中心，间距 L/alpha；
%     3) 同步乘 exp(-j*2*pi*fc*(alpha-1)*t) 预旋转，避免 0.17 s 内
%        数整周相位旋转把相干累加抵消；
%     4) 8192 点补零 FFT + 抛物线插值估残余频偏；
%     5) 总频偏 = fc*(alpha-1) + 残余频偏，输出细化 alpha 与 valid。
%
%   输入：
%     baseband - intermediateF2bb 输出的复基带(DDCOUT)，列向量
%     Fs       - 采样率 (Hz)
%     cfg      - 配置结构体，传 [] 使用默认；可用 cfg.fc 指定载频
%
%   输出：
%     cfoFineHz - 估计的总载波频偏 (Hz)（不是残余频偏）
%     infoFine  - 辅助信息，含 .valid / .dopplerFactor / .delaySamples /
%                 .residualCfoHz / .peakToFloorDb / .alignScore 等

if nargin < 2 || isempty(Fs)
    error('compCfoSync:MissingFs', '必须传入采样率 Fs。');
end
if nargin < 3 || isempty(cfg)
    cfg = cfoDefaultConfig();
else
    cfg = cfoMergeConfig(cfoDefaultConfig(), cfg);
end
cfoValidateConfig(cfg, Fs);

cfoBaseband = baseband(:);

% --- 本地 m 序列 ---
cfoMseqBits = mSequenceGen(cfg.M_SEQ_ORDER);
cfoMseqSym  = 2*cfoMseqBits(:) - 1;      % 列向量 ±1
cfoNseq     = numel(cfoMseqSym);

% --- 帧内标称位置（帧首为 LFM）---
cfoLfmLen   = round(cfg.T_lfm * Fs);
cfoGuardLen = round(cfg.T_guard * Fs);
cfoFskSymLen = round(Fs / cfg.R_fsk);
cfoFskLen   = cfg.numMetaBits * cfoFskSymLen;
cfoMseqStart = cfoLfmLen + cfoGuardLen + cfoFskLen + cfoGuardLen + 1;

% --- RRC 匹配滤波：'same' 输出与输入对齐，不额外加 tapHalf ---
cfoRrc = cfoBuildRrc(cfg.L, cfg.tap_half, cfg.rrcAlpha);
cfoBasebandFilt = conv(cfoBaseband, cfoRrc, 'same');

% --- 发射端 m 序列符号中心；接收端位置为 p_tx/alpha ---
cfoSymCenterTx = cfoMseqStart + cfg.tap_half + (0:cfoNseq-1).' * cfg.L;

% --- 第一轮二维搜索 ---
[~, cfoBestDelay, cfoBestAlpha] = cfoSearchGrid( ...
    cfoBasebandFilt, cfoSymCenterTx, cfoMseqSym, Fs, cfg.fc, ...
    cfg.alphaMin:cfg.alphaStep:cfg.alphaMax, cfg.delayRadius);

[cfoTotalCfo, cfoAlphaRefined, cfoResidualCfo, cfoValid, ...
    cfoPeakFloorDb, cfoAlignScore, cfoDemod, cfoPos] = cfoEvaluate( ...
    cfoBasebandFilt, cfoSymCenterTx, cfoMseqSym, Fs, cfg, ...
    cfoBestAlpha, cfoBestDelay);

% --- 第一轮无效时扩大延迟窗做多径兜底 ---
if ~cfoValid
    [~, cfoBestDelay, cfoBestAlpha] = cfoSearchGrid( ...
        cfoBasebandFilt, cfoSymCenterTx, cfoMseqSym, Fs, cfg.fc, ...
        cfg.alphaMin:cfg.alphaStep:cfg.alphaMax, cfg.delayFallback);
    [cfoTotalCfo, cfoAlphaRefined, cfoResidualCfo, cfoValid, ...
        cfoPeakFloorDb, cfoAlignScore, cfoDemod, cfoPos] = cfoEvaluate( ...
        cfoBasebandFilt, cfoSymCenterTx, cfoMseqSym, Fs, cfg, ...
        cfoBestAlpha, cfoBestDelay);
end

cfoFineHz = cfoTotalCfo;

infoFine = struct();
infoFine.cfoFineHz      = cfoTotalCfo;      % 总频偏（兼容旧字段名）
infoFine.totalCfoHz     = cfoTotalCfo;
infoFine.residualCfoHz  = cfoResidualCfo;
infoFine.dopplerFactor  = cfoAlphaRefined;
infoFine.alphaGridBest  = cfoBestAlpha;
infoFine.delaySamples   = cfoBestDelay;
infoFine.demod          = cfoDemod;
infoFine.spectrum       = abs(fft(cfoDemod, cfg.nFft));
infoFine.peakToFloorDb  = cfoPeakFloorDb;
infoFine.alignScore     = cfoAlignScore;
infoFine.valid          = cfoValid;
infoFine.sampleIdx      = cfoPos;
infoFine.mseqSym        = cfoMseqSym;
infoFine.cfgUsed        = cfg;

fprintf('CFO 精估计完成（RRC 匹配 + m 序列二维搜索）\n');
fprintf('  m 序列：%d 阶 / %d 符号，锁定延迟 %d，alpha=%.6f\n', ...
        cfg.M_SEQ_ORDER, cfoNseq, cfoBestDelay, cfoBestAlpha);
fprintf('  残余 CFO = %.3f Hz，总 CFO = %.3f Hz，alpha=%.8f\n', ...
        cfoResidualCfo, cfoTotalCfo, cfoAlphaRefined);
fprintf('  峰底比 = %.1f dB，对齐度 = %.3f，有效性 = %d\n', ...
        cfoPeakFloorDb, cfoAlignScore, cfoValid);
end

%% ---------------- 子函数 ----------------
function [bestScore, bestDelay, bestAlpha] = cfoSearchGrid( ...
    basebandFilt, symCenterTx, mseqSym, Fs, fc, alphaGrid, delayRadius)
% 延迟 × 多普勒因子二维搜索；相干相关前先做候选频偏预旋转。
cfoDelayVec = -delayRadius:delayRadius;
bestScore = -inf;
bestDelay = 0;
bestAlpha = 1;
cfoNSample = numel(basebandFilt);
for cfoAlphaCand = alphaGrid
    % p_rx = p_tx / alpha，再叠加 LFM 切片残留偏移
    cfoPosMat = symCenterTx / cfoAlphaCand + cfoDelayVec;   % Nseq x nDelay
    cfoPosMat = max(1, min(cfoNSample, cfoPosMat));
    cfoSeg = interp1((1:cfoNSample).', basebandFilt, cfoPosMat, 'linear', 0);
    cfoPreRot = exp(-1j * 2 * pi * fc * (cfoAlphaCand - 1) * (cfoPosMat / Fs));
    cfoScoreVec = abs(sum(cfoSeg .* conj(mseqSym) .* cfoPreRot, 1));
    [cfoScoreMax, cfoScoreIdx] = max(cfoScoreVec);
    if cfoScoreMax > bestScore
        bestScore = cfoScoreMax;
        bestDelay = cfoDelayVec(cfoScoreIdx);
        bestAlpha = cfoAlphaCand;
    end
end
end

function [totalCfo, alphaRefined, residualCfo, valid, peakFloorDb, alignScore, demod, pos] = ...
    cfoEvaluate(basebandFilt, symCenterTx, mseqSym, Fs, cfg, alphaCand, delayCand)
% 锁定 (delay, alpha) 后去调制，补零 FFT + 抛物线插值估残余频偏。
cfoNSample = numel(basebandFilt);
pos = symCenterTx / alphaCand + delayCand;
pos = max(1, min(cfoNSample, pos));
rSym = interp1((1:cfoNSample).', basebandFilt, pos, 'linear', 0);
preRot = exp(-1j * 2 * pi * cfg.fc * (alphaCand - 1) * (pos / Fs));
demod = rSym .* conj(mseqSym) .* preRot;

Yspec = fft(demod, cfg.nFft);
magSpec = abs(Yspec);
[~, peakBin] = max(magSpec);

% 抛物线插值（首尾环绕）
binL = mod(peakBin - 2, cfg.nFft) + 1;
binR = mod(peakBin, cfg.nFft) + 1;
den = magSpec(binL) - 2 * magSpec(peakBin) + magSpec(binR);
if abs(den) > eps
    delta = 0.5 * (magSpec(binL) - magSpec(binR)) / den;
else
    delta = 0;
end
fBin = (peakBin - 1 + delta) / cfg.nFft;   % cycles/symbol
if fBin > 0.5
    fBin = fBin - 1;
end
% 接收端符号率被缩放为 alpha*Fs/L
residualCfo = fBin * alphaCand * Fs / cfg.L;

totalCfo = cfg.fc * (alphaCand - 1) + residualCfo;
alphaRefined = 1 + totalCfo / cfg.fc;

peakFloorDb = 20 * log10((max(magSpec) + eps) / (median(magSpec) + eps));
alignScore = abs(sum(demod)) / (sum(abs(demod)) + eps);
valid = isfinite(totalCfo) && abs(totalCfo) <= cfg.maxAbsCfoHz ...
    && peakFloorDb >= cfg.minPeakToFloorDb ...
    && alignScore >= cfg.minAlignScore;
end

function rrc = cfoBuildRrc(L, tapHalf, rolloff)
% 与发射端 sym2wav 一致的 RRC 匹配滤波器。
rrc = zeros(1, 2*tapHalf + 1);
for n = 1:numel(rrc)
    tau = (-tapHalf + n - 1) / L;
    if tau == 0
        rrc(n) = 1 - rolloff + 4 * rolloff / pi;
    elseif abs(tau) == 1 / (4 * rolloff)
        rrc(n) = rolloff / sqrt(2) * ((1 + 2/pi) * sin(pi / (4 * rolloff)) ...
            + (1 - 2/pi) * cos(pi / (4 * rolloff)));
    else
        p = pi * tau;
        rrc(n) = (sin(p * (1 - rolloff)) + 4 * rolloff * tau * cos(p * (1 + rolloff))) ...
            / (p * (1 - (4 * rolloff * tau)^2));
    end
end
rrc = rrc / max(abs(rrc));
end

function cfg = cfoDefaultConfig()
cfg.M_SEQ_ORDER  = 10;      % m序列阶数（周期 1023）
cfg.L            = 8;       % 过采样倍数，与 sym2wav 一致
cfg.tap_half     = 64;      % RRC 单边抽头
cfg.T_lfm        = 0.1;     % LFM 时长，用于帧内定位
cfg.T_guard      = 0.02;    % 保护间隔
cfg.R_fsk        = 100;     % FSK 符号率（定位 FSK 段长度）
cfg.numMetaBits  = 96;      % FSK 帧头比特数
cfg.fc           = 12000;   % 载波频率，用于候选频偏预旋转
cfg.rrcAlpha     = 0.25;    % RRC 滚降，与发射端一致
% 二维搜索范围：0.99~1.01 覆盖 ±15 m/s（c=1500 m/s）；步进 1e-4
% 使候选残余频偏在 0.17 s 内小于 0.21 周，保证相干累加不塌陷。
% MODIFIED (WP6): 由 0.996~1.004（±6 m/s）扩到 0.99~1.01（±15 m/s）。
% 原因：estCfoRough 依赖单段上扫 LFM，存在距离-多普勒耦合，三径以上无法
% 给出可靠粗 CFO，不能作为兜底；精估必须自行覆盖全速域，避免速度超界时
% 锁在网格边界后回退到无效粗估。
cfg.alphaMin     = 0.99;
cfg.alphaMax     = 1.01;
cfg.alphaStep    = 1e-4;
cfg.delayRadius  = 80;      % 第一轮延迟搜索半径（采样点）
cfg.delayFallback = 256;    % 多径兜底搜索半径
cfg.nFft         = 8192;    % 补零 FFT 长度
cfg.maxAbsCfoHz  = 500;     % 物理有效范围
cfg.minPeakToFloorDb = 8;   % 峰值/底噪门限
cfg.minAlignScore    = 0.25;% 去调制序列对齐度门限
end

function cfg = cfoMergeConfig(defaults, supplied)
cfg = defaults;
names = fieldnames(supplied);
for k = 1:numel(names)
    cfg.(names{k}) = supplied.(names{k});
end
end

function cfoValidateConfig(cfg, Fs)
if ~isscalar(Fs) || ~isfinite(Fs) || Fs <= 0
    error('compCfoSync:InvalidFs', 'Fs 必须为正数标量。');
end
if ~isscalar(cfg.L) || cfg.L < 1 || cfg.L ~= round(cfg.L)
    error('compCfoSync:InvalidL', 'L 必须为正整数。');
end
if ~isscalar(cfg.tap_half) || cfg.tap_half < 0
    error('compCfoSync:InvalidTapHalf', 'tap_half 必须为非负数。');
end
if ~isscalar(cfg.T_lfm) || cfg.T_lfm <= 0 || ~isscalar(cfg.T_guard) || cfg.T_guard < 0
    error('compCfoSync:InvalidTiming', 'T_lfm>0、T_guard>=0。');
end
if ~isscalar(cfg.R_fsk) || cfg.R_fsk <= 0
    error('compCfoSync:InvalidRfsk', 'R_fsk 必须为正数。');
end
if ~isscalar(cfg.numMetaBits) || cfg.numMetaBits < 1 ...
        || cfg.numMetaBits ~= round(cfg.numMetaBits)
    error('compCfoSync:InvalidNumBits', 'numMetaBits 必须为正整数。');
end
if ~isscalar(cfg.fc) || cfg.fc <= 0 || cfg.fc >= Fs/2
    error('compCfoSync:InvalidFc', 'fc 必须满足 0 < fc < Fs/2。');
end
if ~isscalar(cfg.rrcAlpha) || cfg.rrcAlpha <= 0 || cfg.rrcAlpha > 1
    error('compCfoSync:InvalidRrcAlpha', 'rrcAlpha 必须在 (0,1]。');
end
if ~isscalar(cfg.alphaMin) || ~isscalar(cfg.alphaMax) || ...
        cfg.alphaMin <= 0 || cfg.alphaMax <= cfg.alphaMin
    error('compCfoSync:InvalidAlphaRange', 'alpha 搜索范围非法。');
end
if ~isscalar(cfg.alphaStep) || cfg.alphaStep <= 0
    error('compCfoSync:InvalidAlphaStep', 'alphaStep 必须为正数。');
end
if ~isscalar(cfg.delayRadius) || cfg.delayRadius < 0 ...
        || cfg.delayRadius ~= round(cfg.delayRadius)
    error('compCfoSync:InvalidDelayRadius', 'delayRadius 必须为非负整数。');
end
if ~isscalar(cfg.nFft) || cfg.nFft < 1024 || cfg.nFft ~= 2^nextpow2(cfg.nFft)
    error('compCfoSync:InvalidNfft', 'nFft 必须为不小于 1024 的 2 的幂。');
end
end
