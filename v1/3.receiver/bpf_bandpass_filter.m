function [rxBpf, bpfInfo, cfgBpf] = bpf_bandpass_filter(rxChannel, Fs, cfgBpf)
%BPF_BANDPASS_FILTER 接收端第一级带通滤波器（BPF）。
%   [RXBPF, INFO] = BPF_BANDPASS_FILTER(RXCHANNEL, FS, CFG) 对水声信道
%   输出 RXCHANNEL 进行有限长 FIR 带通滤波，保留上变频后目标通信信号
%   所在频带，抑制带外环境噪声、邻频干扰和直流分量。输出 RXBPF 应作为
%   接收端后续 LFM 同步、帧头检测、CFO 估计和下变频模块的输入。
%
%   在完整链路中的位置：
%       发射端上变频波形 -> 水声信道 -> RXCHANNEL -> 本 BPF -> 同步模块
%
%   输入参数：
%     RXCHANNEL - 水声信道函数 uwacoustic_channel 的输出波形。通常为
%                 实值带通信号；行向量和列向量均可，函数内部转为列向量。
%     FS        - 采样率，单位 Hz。必须与发射端和水声信道使用的采样率一致。
%     CFG       - 可选配置结构体。省略或传入 [] 时使用以下默认值：
%                   centerFrequency = 12000 Hz  （目标载波中心频率）
%                   signalBandwidth = 4000 Hz   （目标信号占用带宽）
%                   guardBandwidth  = 1000 Hz   （每侧保护带）
%                   filterOrder     = 160        （FIR 阶数，必须为偶数）
%                   compensateGroupDelay = false （是否补偿 FIR 固有延迟）
%
%   CFG 参数含义：
%     centerFrequency：发射端 UpConvert 使用的载波频率 Fc，单位 Hz。
%     signalBandwidth：包含 RRC 滚降后的实际占用总带宽，单位 Hz；不是
%                      符号率。建议由发射端的符号率和 RRC 滚降系数确定。
%     guardBandwidth ：带宽两端为多普勒偏移、滤波过渡带预留的单侧余量，
%                      单位 Hz。速度较大或频率偏移较大时应适当增加。
%     filterOrder    ：FIR 滤波器阶数。阶数越大，带外抑制越好、过渡带越窄，
%                      但运算量和群延迟也越大。必须是偶数以获得整数群延迟。
%     compensateGroupDelay：false 表示保留真实因果滤波延迟，适合完整接收机
%                      仿真；true 会向前移动输出以补偿延迟，便于画图比较，
%                      但末尾会补零，可能影响最后几个符号。
%
%   输出参数：
%     RXBPF - 经过 BPF 的接收波形，长度与 RXCHANNEL 相同，始终为列向量。
%     INFO  - 滤波器真值，包括 taps（FIR 系数）、passbandHz（实际通带）、
%             groupDelaySamples（群延迟采样点）和 config（完整配置）。
%
%   本实现使用本地生成的加窗理想 FIR 系数，不依赖 fir1、designfilt 等
%   额外工具箱函数。实值带通信号会自然同时保留正、负两个对称频带。

if nargin < 2 || isempty(Fs)
    error('bpf_bandpass_filter:MissingFs', '必须指定采样率 Fs。');
end
if nargin < 3 || isempty(cfgBpf)
    cfg = default_bpf_config(Fs);
else
    cfg = merge_config(default_bpf_config(Fs), cfgBpf);
end
validate_config(cfg, Fs);

rxChannel = rxChannel(:);
if isempty(rxChannel)
    rxBpf = rxChannel;
    info = struct('taps', [], 'passbandHz', [], 'groupDelaySamples', 0, ...
        'config', cfg);
    bpfInfo = info;
    return;
end

% 实际通带由信号占用带宽和两侧保护带共同决定。例如 Fc=12 kHz、
% signalBandwidth=4 kHz、guardBandwidth=1 kHz 时，通带为 9~15 kHz。
halfBandwidth = cfg.signalBandwidth / 2 + cfg.guardBandwidth;
lowCutoffHz = cfg.centerFrequency - halfBandwidth;
highCutoffHz = cfg.centerFrequency + halfBandwidth;

% 理想低通冲激响应为 2*f/Fs*sinc(2*f*n/Fs)。将高截止低通减去低截止
% 低通即可得到理想带通响应；再乘汉宁窗以减小截断造成的频谱旁瓣。
groupDelay = cfg.filterOrder / 2;
n = (-groupDelay:groupDelay).';
idealHighpass = 2 * highCutoffHz / Fs * sinc(2 * highCutoffHz * n / Fs);
idealLowpass = 2 * lowCutoffHz / Fs * sinc(2 * lowCutoffHz * n / Fs);
window = 0.5 + 0.5 * cos(pi * n / groupDelay);
taps = (idealHighpass - idealLowpass) .* window;

% 对中心频率处的幅度进行归一化，保证理想情况下目标载波不被整体放大或
% 缩小。freqResponse 是 FIR 在 Fc 处的复频响。
freqResponse = sum(taps .* exp(-1j * 2 * pi * cfg.centerFrequency * n / Fs));
taps = taps / abs(freqResponse);

% filter 代表实际可实时实现的因果 FIR，会带来 filterOrder/2 个采样点
% 的固定群延迟。后续同步模块可利用 INFO 中的该值对齐帧头位置。
rxBpf = filter(taps, 1, rxChannel);
if cfg.compensateGroupDelay
    % 仅用于离线观察或已知帧长度的处理；末尾补零对应尚未到达的滤波输出。
    rxBpf = [rxBpf(groupDelay + 1:end); zeros(groupDelay, 1, 'like', rxBpf)];
end

info = struct();
info.taps = taps;
info.passbandHz = [lowCutoffHz, highCutoffHz];
info.groupDelaySamples = groupDelay;
info.groupDelaySeconds = groupDelay / Fs;
info.config = cfg;
bpfInfo = info;
end

function cfg = default_bpf_config(~)
% 默认值对应 12 kHz 附近的带通信号；接入实际发射端后应按其 Fc 和带宽修改。
cfg.centerFrequency = 12000;
cfg.signalBandwidth = 4000;
cfg.guardBandwidth = 1000;
cfg.filterOrder = 160;
cfg.compensateGroupDelay = false;
end

function cfg = merge_config(defaults, supplied)
% 用户仅需指定需要覆盖的字段，其余参数保持合理默认值。
cfg = defaults;
names = fieldnames(supplied);
for k = 1:numel(names)
    cfg.(names{k}) = supplied.(names{k});
end
end

function validate_config(cfg, Fs)
% 在设计滤波器前检查物理频率范围与 FIR 对称性，防止非法通带导致失真。
requiredFields = {'centerFrequency', 'signalBandwidth', 'guardBandwidth', ...
    'filterOrder', 'compensateGroupDelay'};
for k = 1:numel(requiredFields)
    if ~isfield(cfg, requiredFields{k})
        error('bpf_bandpass_filter:MissingConfig', ...
            '配置缺少字段 %s。', requiredFields{k});
    end
end
if ~isscalar(Fs) || ~isfinite(Fs) || Fs <= 0
    error('bpf_bandpass_filter:InvalidFs', 'Fs 必须为正数标量。');
end
if ~isscalar(cfg.centerFrequency) || ~isfinite(cfg.centerFrequency) || ...
        cfg.centerFrequency <= 0
    error('bpf_bandpass_filter:InvalidCenterFrequency', ...
        'centerFrequency 必须为正数标量。');
end
if ~isscalar(cfg.signalBandwidth) || cfg.signalBandwidth <= 0 || ...
        ~isfinite(cfg.signalBandwidth)
    error('bpf_bandpass_filter:InvalidSignalBandwidth', ...
        'signalBandwidth 必须为正数标量。');
end
if ~isscalar(cfg.guardBandwidth) || cfg.guardBandwidth < 0 || ...
        ~isfinite(cfg.guardBandwidth)
    error('bpf_bandpass_filter:InvalidGuardBandwidth', ...
        'guardBandwidth 必须为非负数标量。');
end
if ~isscalar(cfg.filterOrder) || cfg.filterOrder < 2 || ...
        cfg.filterOrder ~= round(cfg.filterOrder) || mod(cfg.filterOrder, 2) ~= 0
    error('bpf_bandpass_filter:InvalidFilterOrder', ...
        'filterOrder 必须是不小于 2 的偶数整数。');
end
halfBandwidth = cfg.signalBandwidth / 2 + cfg.guardBandwidth;
if cfg.centerFrequency - halfBandwidth <= 0 || ...
        cfg.centerFrequency + halfBandwidth >= Fs / 2
    error('bpf_bandpass_filter:InvalidPassband', ...
        '通带必须严格位于 0 和 Fs/2 之间，请检查 Fc、带宽和采样率。');
end
end
