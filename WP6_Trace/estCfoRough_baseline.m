function [cfoHz, infoCfo] = estCfoRough_baseline(rxFrame, Fs, info, cfg)
%ESTCFOROUGH 接收端 CFO 粗估计（基于 LFM 解线频 / dechirp）
%   [cfoHz, infoCfo] = ESTCFOROUGH(rxFrame, Fs, info, cfg)
%   输入：
%     rxFrame - lfm_sync 输出的帧波形（列向量，帧首即 LFM 起始）
%     Fs      - 采样率 (Hz)，收发一致
%     info    - 上游 info 结构体
%     cfg     - 配置结构体，传 [] 使用默认
%   输出：
%     cfoHz   - 估计的载波频偏 (Hz)，约等于 fc*(dopplerFactor-1)
%     infoCfo - 辅助信息结构体：
%               .cfoHz / .dopplerFactor / .velocity / .corrPeak
%               .beat（解线频拍频）.freqAxis .beatSpectrum .cfgUsed
%
%   原理：水声信道对整帧施加宽带多普勒，接收 LFM 相对本地参考存在频移。
%   对接收 LFM 段做解析化后，与本地 LFM 参考的"相位共轭"相乘（解线频），
%   残留为近似单频的拍频信号；其 FFT 峰值频率即为粗多普勒频偏。
%   数学公式：
%       beat(t) = A * exp(j*2π*Δf*t) + noise，其中 Δf = CFO
%       利用 FFT 估计 Δf 的精度 ≈ Fs / N_fft（约 10Hz 量级）
%   说明：本步为"粗"估计，分辨率约 Fs/N_lfm（=10 Hz 量级）；
%        后续 m 序列模块做精 CFO 细化。

if nargin < 2 || isempty(Fs)
    error('estCfoRough_baseline:MissingFs', '必须传入采样率 Fs。');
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
    fc = info.config.centerFrequency;
else
    fc = cfg.fc;
end

rxFrame = rxFrame(:);
T_lfm = cfg.T_lfm;
B_lfm = cfg.B_lfm;
lfmLen = round(T_lfm * Fs);
if numel(rxFrame) < lfmLen
    error('estCfoRough_baseline:ShortFrame', ...
        'rxFrame 长度 %d 不足一个 LFM 段 %d 点。', numel(rxFrame), lfmLen);
end

rxLfm = rxFrame(1:lfmLen);

% --- 本地 LFM 参考（与 frameGenerate 同公式）---
t = (0:lfmLen-1).' / Fs;
k_lfm = B_lfm / T_lfm;
refPhase = 2*pi * (fc * t + 0.5 * k_lfm * t.^2);

% --- 解析信号 ---
rxAna = analytic_signal(rxLfm);

% --- 解线频：乘参考相位共轭，残留即多普勒拍频（近似单频）---
beat = rxAna .* exp(-1j * refPhase);

% --- FFT 找拍频峰值（含符号）---
N = lfmLen;
Bspec = fft(beat);
freqAxis = fft_freq(N, Fs);
[corrPeak, idx] = max(abs(Bspec));
cfoHz = freqAxis(idx);

% --- 等效宽带多普勒因子与径向速度（cfoHz ≈ fc*(alpha-1)）---
dopplerFactor = 1 + cfoHz / fc;
velocity = (dopplerFactor - 1) * cfg.soundSpeed;

infoCfo = struct();
infoCfo.cfoHz = cfoHz;
infoCfo.dopplerFactor = dopplerFactor;
infoCfo.velocity = velocity;
infoCfo.corrPeak = corrPeak;
infoCfo.beat = beat;
infoCfo.freqAxis = freqAxis;
infoCfo.beatSpectrum = abs(Bspec);
infoCfo.fc = fc;
infoCfo.cfgUsed = cfg;

fprintf('CFO 粗估计完成\n');
fprintf('  LFM 段长度：%d 点 (%.3f s)\n', lfmLen, T_lfm);
fprintf('  粗 CFO = %.2f Hz，多普勒因子 = %.6f，等效径向速度 = %.3f m/s\n', ...
        cfoHz, dopplerFactor, velocity);
fprintf('  估计分辨率 ≈ %.2f Hz（后续 m 序列做精估计）\n', Fs / lfmLen);
end

%% ---------------- 子函数 ----------------
function cfg = default_cfo_config()
cfg.fc         = 12000;   % 载波频率 (Hz)
cfg.T_lfm      = 0.1;     % LFM 持续时间 (s)
cfg.B_lfm      = 5000;    % LFM 扫频带宽 (Hz)
cfg.soundSpeed = 1500;    % 声速 (m/s)，用于换算径向速度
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
    error('estCfoRough_baseline:InvalidFs', 'Fs 必须为正数标量。');
end
if ~isscalar(cfg.fc) || cfg.fc <= 0
    error('estCfoRough_baseline:InvalidFc', 'fc 必须为正数。');
end
if ~isscalar(cfg.T_lfm) || cfg.T_lfm <= 0
    error('estCfoRough_baseline:InvalidTlfm', 'T_lfm 必须为正数。');
end
if ~isscalar(cfg.B_lfm) || cfg.B_lfm <= 0
    error('estCfoRough_baseline:InvalidBlfm', 'B_lfm 必须为正数。');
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
