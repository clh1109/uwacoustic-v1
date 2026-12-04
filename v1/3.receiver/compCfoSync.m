function [cfoFineHz, infoFine] = compCfoSync(baseband, Fs, cfg)
%COMPCFOSYNC 接收端 CFO 精估计（基于 m 序列导频）
%   [cfoFineHz, infoFine] = COMPCFOSYNC(baseband, Fs, cfg)
%   输入：
%     baseband - intermediateF2bb 输出的复基带(DDCOUT)，列向量
%     Fs       - 采样率 (Hz)，收发一致
%     cfg      - 配置结构体，传 [] 使用默认
%   输出：
%     cfoFineHz - 精估计的残余载波频偏 (Hz)
%     infoFine  - 辅助信息：
%                 .cfoFineHz .demod（去调制后的符号率序列）.spectrum .freqAxis
%                 .mseqSym（本地 m 序列）.sampleIdx .cfgUsed
%
%   原理：基带中 m 序列导频携带残余 CFO。在 RRC 符号峰处按符号率采样，
%        乘本地 m 序列共轭去调制，得近似单频复指数 e^{j*2π*cfo*m*Tsym}；
%        其 FFT 峰值频率即残余 CFO。
%        分辨率 ≈ Fs/(N_mseq*L)；无模糊范围 ±Fs/(2L)。

if nargin < 2 || isempty(Fs)
    error('compCfoSync:MissingFs', '必须传入采样率 Fs。');
end
if nargin < 3 || isempty(cfg)
    cfg = default_cfofine_config();
else
    cfg = merge_config(default_cfofine_config(), cfg);
end
validate_config(cfg, Fs);

baseband = baseband(:);

% --- 本地 m 序列 --- 
mSeqBits = mSequenceGen(cfg.M_SEQ_ORDER);
mseqSym  = 2*mSeqBits.' - 1;          % ±1 行向量
mSeqSymLen = numel(mseqSym);

% --- 帧内偏移定位 m 序列段（帧首为 LFM，与 lfm_sync/intermediateF2bb 一致）---
lfmLen   = round(cfg.T_lfm * Fs);
guardLen = round(cfg.T_guard * Fs);
Ns       = round(Fs / cfg.R_fsk);
fskLen   = cfg.numMetaBits * Ns;
mStart   = lfmLen + guardLen + fskLen + guardLen + 1;     % m序列起始(1-based)

% 符号中心：m序列内第 m 个符号峰 = mStart + m*L + tap_half（RRC 群延迟）
sampleIdx = mStart + (0:mSeqSymLen-1) * cfg.L + cfg.tap_half;
if sampleIdx(end) > numel(baseband)
    error('compCfoSync:ShortBaseband', ...
        'baseband 长度 %d 不足以覆盖 m 序列符号中心(需到 %d)。', ...
        numel(baseband), sampleIdx(end));
end

% --- 符号率采样 + 去调制 ---
rSym = baseband(sampleIdx);                 % 接收到的 m 序列符号（复）
demod = rSym(:) .* conj(mseqSym(:));          % 去调制：留下 e^{j*2π*cfo*m*Tsym} + 噪声

% --- FFT 找峰值频率（符号率域，有符号）---
N = mSeqSymLen;
Yspec = fft(demod);
freqAxis = signed_freq(N);                  % cycles/sample（符号域），有符号
[~, idx] = max(abs(Yspec));
fSym = freqAxis(idx);                       % cycles per symbol
cfoFineHz = fSym * Fs / cfg.L;              % 还原到 Hz

infoFine = struct();
infoFine.cfoFineHz = cfoFineHz;
infoFine.demod     = demod;
infoFine.spectrum  = abs(Yspec);
infoFine.freqAxis  = freqAxis * (Fs / cfg.L);   % 换算成 Hz 的频率轴
infoFine.mseqSym   = mseqSym;
infoFine.sampleIdx = sampleIdx;
infoFine.cfgUsed   = cfg;

fprintf('CFO 精估计完成（m 序列导频）\n');
fprintf('  m 序列：%d 阶 / %d 符号，符号中心 %d..%d\n', ...
        cfg.M_SEQ_ORDER, mSeqSymLen, sampleIdx(1), sampleIdx(end));
fprintf('  精残余 CFO = %.2f Hz（分辨率 ≈ %.2f Hz，范围 ±%.0f Hz）\n', ...
        cfoFineHz, Fs/(mSeqSymLen*cfg.L), Fs/(2*cfg.L));
end

%% ---------------- 子函数 ----------------
function cfg = default_cfofine_config()
cfg.M_SEQ_ORDER  = 10;      % m序列阶数（周期 1023）
cfg.L            = 8;       % 过采样倍数，与 sym2wav 一致
cfg.tap_half     = 64;      % RRC 单边抽头（用于符号峰定位）
cfg.T_lfm        = 0.1;     % LFM 时长，用于帧内定位
cfg.T_guard      = 0.02;    % 保护间隔
cfg.R_fsk        = 100;     % FSK 符号率（定位 FSK 段长度）
% MODIFIED: 与新的 96 bit 协议帧头保持一致。
cfg.numMetaBits  = 96;      % FSK 帧头比特数
end

function cfg = merge_config(defaults, supplied)
cfg = defaults;
names = fieldnames(supplied);
for k = 1:numel(names)
    cfg.(names{k}) = supplied.(names{k});
end
end

function validate_config(cfg, Fs)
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
end

function f = signed_freq(N)
% 有符号 FFT 频率轴（cycles/sample）：bin>N/2 折回负频
f = (0:N-1).' / N;
f(f > 0.5) = f(f > 0.5) - 1;
end
