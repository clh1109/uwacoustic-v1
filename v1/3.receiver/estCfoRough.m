function [cfoHz, infoCfo] = estCfoRough(rxFrame, Fs, info, cfg)
%ESTCFOROUGH 接收端 CFO 粗估计（基于 LFM 解线频 / dechirp）
%   [cfoHz, infoCfo] = ESTCFOROUGH(rxFrame, Fs, info, cfg)
%   输入：
%     rxFrame - lfm_sync 输出的帧波形（列向量，帧首即 LFM 起始）
%     Fs      - 采样率 (Hz)，收发一致
%     info    - 上游 info 结构体
%     cfg     - 配置结构体，传 [] 使用默认
%   输出：
%     cfoHz   - 估计的载波频偏 (Hz)，约等于 fc*(dopplerFactor-1)
%     infoCfo - 辅助信息结构体，主要字段：
%               .cfoHz / .dopplerFactor / .velocity / .corrPeak
%               .beat / .freqAxis / .beatSpectrum / .cfgUsed
%               .cfoFromPeakHz      - 旧口径（拍频频谱取峰）结果，仅作对照
%               .alphaRough         - 由拍频调频率反推的宽带多普勒因子
%               .chirpRateHzPerSec  - 拍频调频率实测值
%               .startOffsetSamples - 由第二遍单频拍频反推的帧起点偏差
%               .refinePasses / .fitSampleCount / .method
%
%   原理：水声信道对整帧施加宽带多普勒 y(t)=x(alpha*t)。接收 LFM 与本地
%   参考解线频后，残留拍频不是单频，而是「一次项 + 二次项」的调频信号：
%     beatPhase(t) = 2*pi*[ fc*(alpha-1)*t + 0.5*k*(alpha^2-1)*t^2 ]
%                    + 2*pi*k*deltaT*t
%   其中 deltaT 为帧起点偏差引入的时移，只污染一次项（线性项）；二次项
%   0.5*k*(alpha^2-1) 与起点偏差无关。
%
%   MODIFIED (WP6) 因此不再用「拍频频谱取峰」估 CFO：该做法把一次项整体
%   当作 CFO，一旦 lfm_sync 的帧起点在多普勒下有偏差（实测 v=±3 m/s 时约
%   ±33 采样，折算 ±34 Hz），就会把真实 CFO 完全抵消，输出恒定落在 DC
%   附近。本版改为：
%     1) 对拍频相位做二次多项式拟合，取二次项反推 alpha：
%            chirpRate = k*(alpha^2-1)，alpha = sqrt(1 + chirpRate/k)
%        CFO 由 cfo = fc*(alpha-1) 给出，对起点偏差免疫；
%     2) 用 alpha 把接收段重采样回标称时间轴，第二遍解线频后拍频退化为
%        单频，其频率 = k*deltaT/Fs，据此反推帧起点偏差，供诊断使用；
%     3) 二次拟合不可信时回退到「拍频频谱取峰」旧口径，保证不输出荒谬值。
%   输出仍为标量 CFO，不改变任何数据数组长度，下游维度契约不变。

if nargin < 2 || isempty(Fs)
    error('estCfoRough:MissingFs', '必须传入采样率 Fs。');
end
if nargin < 3 || isempty(info)
    info = struct('config', struct('centerFrequency', 12000));
end
if nargin < 4 || isempty(cfg)
    cfg = default_cfo_config();
else
    cfg = merge_config(default_cfo_config(), cfg);
end
validate_config(cfg, Fs);

% 取 fc：优先 info.config.centerFrequency（与 BPF/LFM 同源），否则 cfg.fc
if isfield(info, 'config') && isfield(info.config, 'centerFrequency')
    roughFc = info.config.centerFrequency;
else
    roughFc = cfg.fc;
end

rxFrame = rxFrame(:);
roughTLfm = cfg.T_lfm;
roughBLfm = cfg.B_lfm;
rghLfmLenNominal = round(roughTLfm * Fs);
if numel(rxFrame) < rghLfmLenNominal
    error('estCfoRough:ShortFrame', ...
        'rxFrame 长度 %d 不足一个 LFM 段 %d 点。', numel(rxFrame), rghLfmLenNominal);
end

% --- 本地 LFM 参考（标称长度，与 frameGenerate 同公式）---
roughTimeAxis = (0:rghLfmLenNominal-1).' / Fs;
roughChirpRate = roughBLfm / roughTLfm;
roughRefPhase = 2*pi * (roughFc * roughTimeAxis + 0.5 * roughChirpRate * roughTimeAxis.^2);

% --- 第一遍：标称段解线频，二次相位拟合反推 alpha ---
rghSegFirst = rxFrame(1:rghLfmLenNominal);
[rghPeakFirst, rghBeatFirst, rghSpecFirst, rghFreqFirst] = ...
    dechirp_spectrum(rghSegFirst, roughRefPhase, Fs);
rghCfoFromPeak = peak_to_cfo(rghSpecFirst, Fs, cfg.peakInterpEnable);

[rghChirpMeas, rghFitOk, rghFitCount, rghFitResidual] = ...
    beat_chirp_rate(rghBeatFirst, Fs, cfg.fitEdgeRatio);

rghAlphaRough = 1;
rghCfoFinal = rghCfoFromPeak;
rghMethod = 'peak';
% 门控：拟合残差过大（低信噪比下相位被噪声带偏）或反推 alpha 越界时，
% 判定调频率不可信，回退到取峰口径。
if rghFitOk && rghFitResidual <= cfg.maxFitResidualRad
    rghAlphaCand = sqrt(1 + rghChirpMeas / roughChirpRate);
    if isreal(rghAlphaCand) && isfinite(rghAlphaCand) ...
            && abs(rghAlphaCand - 1) <= cfg.alphaGuardDeviation
        rghAlphaRough = rghAlphaCand;
        rghCfoFinal = roughFc * (rghAlphaRough - 1);
        rghMethod = 'chirpRate';
    end
end

% --- 第二遍：按 alpha 重采样回标称时间轴，拍频退化为单频，反推帧起点偏差 ---
rghStartOffsetSamples = NaN;
rghLfmLenScaled = rghLfmLenNominal;
rghResampleApplied = false;
rghPassUsed = 1;
rghBeatFinal = rghBeatFirst;
rghSpecFinal = rghSpecFirst;
if strcmp(rghMethod, 'chirpRate')
    rghLfmLenScaled = round(rghLfmLenNominal / rghAlphaRough);
    rghLfmLenScaled = min(max(rghLfmLenScaled, ...
        round(cfg.refineMinSegmentRatio * rghLfmLenNominal)), numel(rxFrame));
    if rghLfmLenScaled ~= rghLfmLenNominal
        rghSrcAxis = (1:rghLfmLenScaled).';
        rghDstAxis = 1 + (0:rghLfmLenNominal-1).' / rghAlphaRough;
        rghDstAxis = min(rghDstAxis, rghLfmLenScaled);
        rghSegAligned = interp1(rghSrcAxis, rxFrame(1:rghLfmLenScaled), rghDstAxis, 'linear', 0);
        rghSegAligned = rghSegAligned(:);
        rghResampleApplied = true;
        [~, rghBeatAligned, rghSpecAligned] = ...
            dechirp_spectrum(rghSegAligned, roughRefPhase, Fs);
        rghResidualHz = peak_to_cfo(rghSpecAligned, Fs, cfg.peakInterpEnable);
        rghStartOffsetSamples = rghResidualHz * Fs / roughChirpRate;
        rghPassUsed = 2;
        rghBeatFinal = rghBeatAligned;
        rghSpecFinal = rghSpecAligned;
    end
end

cfoHz = rghCfoFinal;
corrPeak = rghPeakFirst;
beat = rghBeatFinal;
freqAxis = rghFreqFirst;
Bspec = rghSpecFinal;

% --- 等效宽带多普勒因子与径向速度（cfoHz ≈ fc*(alpha-1)）---
dopplerFactor = 1 + cfoHz / roughFc;
velocity = (dopplerFactor - 1) * cfg.soundSpeed;

infoCfo = struct();
infoCfo.cfoHz = cfoHz;
infoCfo.dopplerFactor = dopplerFactor;
infoCfo.velocity = velocity;
infoCfo.corrPeak = corrPeak;
infoCfo.beat = beat;
infoCfo.freqAxis = freqAxis;
infoCfo.beatSpectrum = abs(Bspec);
infoCfo.fc = roughFc;
infoCfo.cfoFromPeakHz = rghCfoFromPeak;
infoCfo.alphaRough = rghAlphaRough;
infoCfo.chirpRateHzPerSec = rghChirpMeas;
infoCfo.startOffsetSamples = rghStartOffsetSamples;
infoCfo.lfmLenScaled = rghLfmLenScaled;
infoCfo.resampleApplied = rghResampleApplied;
infoCfo.refinePasses = rghPassUsed;
infoCfo.fitSampleCount = rghFitCount;
infoCfo.fitResidualRad = rghFitResidual;
infoCfo.method = rghMethod;
infoCfo.cfgUsed = cfg;

fprintf('CFO 粗估计完成（方法：%s）\n', rghMethod);
fprintf('  拍频调频率 %.1f Hz/s（拟合残差 %.3f rad）-> alpha = %.6f -> 粗 CFO = %.2f Hz\n', ...
        rghChirpMeas, rghFitResidual, rghAlphaRough, cfoHz);
fprintf('  对照：拍频频谱取峰口径 = %.2f Hz\n', rghCfoFromPeak);
fprintf('  帧起点偏差估计 = %.1f 采样（段长 %d，重采样=%d，轮次=%d）\n', ...
        rghStartOffsetSamples, rghLfmLenScaled, rghResampleApplied, rghPassUsed);
fprintf('  多普勒因子 = %.6f，等效径向速度 = %.3f m/s\n', dopplerFactor, velocity);
fprintf('  调频率分辨率 %.1f Hz/s 对应 CFO 分辨率约 %.2f Hz\n', ...
        cfg.chirpRateResolution, roughFc / (2 * roughChirpRate) * cfg.chirpRateResolution);
end

%% ---------------- 子函数 ----------------
function [peakOut, beatOut, specOut, freqOut] = dechirp_spectrum(rxSeg, refPhase, Fs)
%DECHIRP_SPECTRUM 解线频并返回拍频、幅度谱与频率轴。
rxSeg = rxSeg(:);
beatOut = analytic_signal(rxSeg) .* exp(-1j * refPhase);
specOut = abs(fft(beatOut));
freqOut = fft_freq(numel(beatOut), Fs);
peakOut = max(specOut);
end

function cfoOut = peak_to_cfo(specIn, Fs, interpEnable)
%PEAK_TO_CFO 幅度谱取峰（可选抛物线插值）换算为有符号频率。
segLen = numel(specIn);
[~, peakIdx] = max(specIn);
deltaBin = 0;
if interpEnable && segLen >= 3
    idxLeft = mod(peakIdx - 2, segLen) + 1;
    idxRight = mod(peakIdx, segLen) + 1;
    denomCurv = specIn(idxLeft) - 2 * specIn(peakIdx) + specIn(idxRight);
    if abs(denomCurv) > eps
        deltaBin = 0.5 * (specIn(idxLeft) - specIn(idxRight)) / denomCurv;
        deltaBin = min(max(deltaBin, -0.5), 0.5);
    end
end
cfoOut = (peakIdx - 1 + deltaBin) * Fs / segLen;
if cfoOut > Fs/2
    cfoOut = cfoOut - Fs;
end
end

function [chirpRateOut, fitOk, fitCount, residualRms] = beat_chirp_rate(beatIn, Fs, edgeRatio)
%BEAT_CHIRP_RATE 对拍频相位做二次拟合，返回调频率（Hz/s）与拟合残差。
%   拍频相位 = 2*pi*[a + b*n + c*n^2]，调频率 = 2*c*Fs^2/(2*pi) = c*Fs^2/pi。
%   去掉两端 edgeRatio 比例的样本，避开解析信号与补零的边界效应。
beatIn = beatIn(:);
segLen = numel(beatIn);
fitCount = 0;
chirpRateOut = 0;
residualRms = inf;
fitOk = false;
edgeLen = max(1, round(edgeRatio * segLen));
if segLen - 2 * edgeLen < 256
    return;
end
phaseVec = unwrap(angle(beatIn));
fitIdx = (edgeLen+1:segLen-edgeLen).';
phaseFit = phaseVec(fitIdx);
polyCoeff = polyfit(fitIdx, phaseFit, 2);
chirpRateOut = polyCoeff(1) * Fs^2 / pi;
fitCount = numel(fitIdx);
residualRms = sqrt(mean((phaseFit - polyval(polyCoeff, fitIdx)).^2));
fitOk = isfinite(chirpRateOut);
end

function cfg = default_cfo_config()
cfg.fc         = 12000;   % 载波频率 (Hz)
cfg.T_lfm      = 0.1;     % LFM 持续时间 (s)
cfg.B_lfm      = 5000;    % LFM 扫频带宽 (Hz)
cfg.soundSpeed = 1500;    % 声速 (m/s)，用于换算径向速度
cfg.alphaGuardDeviation = 0.01;  % |alpha-1| 上限保护（约 ±15 m/s）
cfg.refineMinSegmentRatio = 0.9; % 缩放段长下限占标称长度的比例
cfg.peakInterpEnable = true;     % 抛物线峰值插值开关
cfg.fitEdgeRatio = 0.1;          % 二次拟合两端剔除比例
cfg.maxFitResidualRad = 0.8;     % 二次拟合残差门限（rad），超限判为不可信
cfg.chirpRateResolution = 1.0;   % 调频率可分辨量（Hz/s），用于换算 CFO 分辨率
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
    error('estCfoRough:InvalidFs', 'Fs 必须为正数。');
end
if ~isscalar(cfg.fc) || cfg.fc <= 0
    error('estCfoRough:InvalidFc', 'fc 必须为正数。');
end
if ~isscalar(cfg.T_lfm) || cfg.T_lfm <= 0
    error('estCfoRough:InvalidTlfm', 'T_lfm 必须为正数。');
end
if ~isscalar(cfg.B_lfm) || cfg.B_lfm <= 0
    error('estCfoRough:InvalidBlfm', 'B_lfm 必须为正数。');
end
if ~isscalar(cfg.alphaGuardDeviation) || cfg.alphaGuardDeviation <= 0 ...
        || cfg.alphaGuardDeviation >= 1
    error('estCfoRough:InvalidAlphaGuard', 'alphaGuardDeviation 必须在 (0,1)。');
end
if ~isscalar(cfg.refineMinSegmentRatio) || cfg.refineMinSegmentRatio <= 0 ...
        || cfg.refineMinSegmentRatio > 1
    error('estCfoRough:InvalidSegmentRatio', 'refineMinSegmentRatio 必须在 (0,1]。');
end
if ~isscalar(cfg.fitEdgeRatio) || cfg.fitEdgeRatio < 0 || cfg.fitEdgeRatio >= 0.4
    error('estCfoRough:InvalidEdgeRatio', 'fitEdgeRatio 必须在 [0,0.4)。');
end
end

function z = analytic_signal(x)
% 解析信号：实信号 -> x + j*Hilbert(x)，通过 FFT 抑制负频实现
N = numel(x);
X = fft(x);
h = ones(N, 1);
if mod(N, 2) == 0
    h(N/2+2:N) = 0;      % 负频置零
    h(2:N/2)   = 2;       % 正频加倍
    % DC(1) 与 Nyquist(N/2+1) 保持 1
else
    h((N+3)/2:N) = 0;
    h(2:(N+1)/2) = 2;
end
z = ifft(X .* h);
end

function f = fft_freq(N, Fs)
% 有符号 FFT 频率轴（与 fft 输出顺序对应）
f = (0:N-1).' * Fs / N;
f(f > Fs/2) = f(f > Fs/2) - Fs;
end
