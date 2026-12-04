function [metaBits, imgInfo, infoFsk] = demodFrameHead(rxFrame, Fs, cfoHz, cfg)
%DEMODFRAMEHEAD 接收端 FSK 帧头解调（恢复 80 bit 元数据）
%   [metaBits, imgInfo, infoFsk] = DEMODFRAMEHEAD(rxFrame, Fs, cfoHz, cfg)
%   输入：
%     rxFrame - lfm_sync 输出的帧波形（列向量，帧首即 LFM 起始）
%     Fs      - 采样率 (Hz)，收发一致
%     cfoHz   - estCfoRough 估计的粗频偏 (Hz)，用于把相关音整体平移对齐；
%               可省略或传 []，默认 0
%     cfg     - 配置结构体，传 [] 使用默认
%   输出：
%     metaBits - 80 bit 行向量 (0/1)
%     imgInfo  - 图像元信息：.imgSize=[M,N,P] .padLen .nBlk
%     infoFsk  - 辅助信息：.corr0 .corr1（每个符号在 f0/f1 的相关幅值）
%               .metaBits .cfgUsed
%
%   原理：FSK 帧头位于 LFM+guard 之后，共 80 bit 连续相位 2-FSK：
%        比特 0 -> f0=fc-delta_f；比特 1 -> f1=fc+delta_f；
%        每符号 Ns=Fs/R_fsk 个采样点。
%        对每个符号分别与 f0/f1 复音做单 bin 相关（非相干），取大者判比特；
%        再按 frameGenerate 的打包格式（MSB 优先）拆出图像元信息。

if nargin < 2 || isempty(Fs)
    error('demodFrameHead:MissingFs', '必须传入采样率 Fs。');
end
if nargin < 3 || isempty(cfoHz)
    cfoHz = 0;
end
if nargin < 4 || isempty(cfg)
    cfg = default_fsk_config();
else
    cfg = merge_config(default_fsk_config(), cfg);
end
validate_config(cfg, Fs);

fc       = cfg.fc;
T_lfm    = cfg.T_lfm;
T_guard  = cfg.T_guard;
R_fsk    = cfg.R_fsk;
delta_f  = cfg.delta_f;
numBits  = cfg.numMetaBits;

% --- 帧内偏移 ---
lfmLen   = round(T_lfm   * Fs);
guardLen = round(T_guard * Fs);
Ns       = round(Fs / R_fsk);                 % 每符号采样点
fskStart = lfmLen + guardLen + 1;             % FSK 段起始索引（帧首为 LFM）
fskLen   = numBits * Ns;

rxFrame = rxFrame(:);
if numel(rxFrame) < fskStart - 1 + fskLen
    error('demodFrameHead:ShortFrame', ...
        'rxFrame 长度 %d 不足以容纳 FSK 帧头（需到 %d）。', ...
        numel(rxFrame), fskStart - 1 + fskLen);
end

% --- 相关音（按粗 CFO 整体平移，对齐接收端实际频率）---
f0 = fc - delta_f + cfoHz;                     % 比特 '0' 频率
f1 = fc + delta_f + cfoHz;                     % 比特 '1' 频率
t_sym = (0:Ns-1).' / Fs;
ref0  = exp(-1j * 2*pi * f0 * t_sym);          % f0 复音（单 bin 相关核）
ref1  = exp(-1j * 2*pi * f1 * t_sym);

% --- 逐符号非相干 FSK 判决 ---
metaBits = zeros(1, numBits);
corr0 = zeros(1, numBits);
corr1 = zeros(1, numBits);
for i = 1:numBits
    idx = fskStart + (i-1)*Ns : fskStart + i*Ns - 1;
    seg = rxFrame(idx);
    c0 = abs(sum(seg .* ref0));                % 与 f0 的相关幅值
    c1 = abs(sum(seg .* ref1));                % 与 f1 的相关幅值
    corr0(i) = c0;
    corr1(i) = c1;
    metaBits(i) = double(c1 >= c0);            % f1 强 -> 比特 1
end

% --- 拆包元信息（与 frameGenerate 的 dec2bits 打包格式互逆，MSB 优先）---
% 布局：imgM(16) imgN(16) imgP(8) padLen(20) nBlk(16) 预留(4)
imgM   = bits2dec(metaBits(1:16),   16);
imgN   = bits2dec(metaBits(17:32),  16);
imgP   = bits2dec(metaBits(33:40),  8);
padLen = bits2dec(metaBits(41:60),  20);
nBlk   = bits2dec(metaBits(61:76),  16);
% MODIFIED: 解析块导频长度和协议版本。
blockPilotLen = bits2dec(metaBits(77:84), 8);
blockGuardLen = bits2dec(metaBits(85:92), 8);
protocolVersion = bits2dec(metaBits(93:96), 4);
% MODIFIED: 旧录波或强噪声导致扩展字段损坏时，采用协议默认值，
% 防止导频长度为零直接破坏后续分块索引。
if blockPilotLen < 1 || blockPilotLen > 256
    blockPilotLen = 256;
end
if blockGuardLen < 1 || blockGuardLen > 256
    blockGuardLen = 192;
end

imgInfo = struct();
imgInfo.imgSize = [imgM, imgN, imgP];
imgInfo.padLen  = padLen;
imgInfo.nBlk    = nBlk;
imgInfo.blockPilotLen = blockPilotLen;
imgInfo.blockGuardLen = blockGuardLen;
imgInfo.protocolVersion = protocolVersion;

infoFsk = struct();
infoFsk.corr0    = corr0;
infoFsk.corr1    = corr1;
infoFsk.metaBits = metaBits;
infoFsk.f0       = f0;
infoFsk.f1       = f1;
infoFsk.fskStart = fskStart;
infoFsk.fskLen   = fskLen;
infoFsk.cfgUsed  = cfg;

fprintf('FSK 帧头解调完成\n');
fprintf('  FSK 段：起始 %d，%d bit × %d 点 = %d 点 (%.3f s)\n', ...
        fskStart, numBits, Ns, fskLen, fskLen/Fs);
fprintf('  解出元信息：imgSize=[%d,%d,%d]  padLen=%d  nBlk=%d\n', ...
        imgM, imgN, imgP, padLen, nBlk);
end

%% ---------------- 子函数 ----------------
function cfg = default_fsk_config()
cfg.fc          = 12000;   % 载波频率 (Hz)
cfg.T_lfm       = 0.1;     % LFM 持续时间 (s)，用于定位 FSK 段
cfg.T_guard     = 0.02;    % 保护间隔 (s)，LFM 与 FSK 之间
cfg.R_fsk       = 100;     % FSK 符号速率 (sym/s)
cfg.delta_f     = 500;     % FSK 两频率间距 (Hz)
% MODIFIED: 帧头增加块导频长度、协议版本和扩展保留字段。
cfg.numMetaBits = 96;      % 帧头总比特数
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
    error('demodFrameHead:InvalidFs', 'Fs 必须为正数标量。');
end
if ~isscalar(cfg.fc) || cfg.fc <= 0
    error('demodFrameHead:InvalidFc', 'fc 必须为正数。');
end
if ~isscalar(cfg.R_fsk) || cfg.R_fsk <= 0
    error('demodFrameHead:InvalidRfsk', 'R_fsk 必须为正数。');
end
if ~isscalar(cfg.delta_f) || cfg.delta_f <= 0
    error('demodFrameHead:InvalidDeltaF', 'delta_f 必须为正数。');
end
if ~isscalar(cfg.numMetaBits) || cfg.numMetaBits < 1 ...
        || cfg.numMetaBits ~= round(cfg.numMetaBits)
    error('demodFrameHead:InvalidNumBits', 'numMetaBits 必须为正整数。');
end
end

function v = bits2dec(bits, nbits)
% MSB-first 解码，与 frameGenerate 的 dec2bits 互逆
weights = 2.^(nbits-1:-1:0).';
v = sum(double(bits(:)) .* weights);
end
