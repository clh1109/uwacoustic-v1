function [syncResult, infoLfm, rxFrameRaw] = lfm_sync(rxBpf, Fs, info, cfg)
%LFM_SYNC 接收端LFM帧同步，与frameGenerate发射端LFM参数严格对齐
%   [SYNCRESULT, INFOLFM, RXFRAMERAW] = LFM_SYNC(RXBPF, FS, INFO, CFG)
% 输入：
%   rxBpf      : 带通滤波之后接收波形（列向量），bpf_bandpass_filter输出rxBpf
%   Fs         : 系统采样率(Hz)，收发必须完全一致
%   info       : bpf_bandpass_filter完整输出info结构体
%   cfg        : LFM同步配置结构体；传[]使用默认，与frameGenerate参数同源
%
% 输出：
%   syncResult : 同步结果结构体
%       .detected      : bool，true检测到LFM帧头；false未检测
%       .frameStartIdx : 帧起始采样点（已经补偿BPF群延迟，相对于rxBpf的索引）
%       .peakVal       : 互相关峰值
%       .threshold     : 实际使用检测门限
%   infoLfm    : 辅助信息结构体
%       .tapsRefLfm    : LFM本地参考波形
%       .corrOut       : 互相关输出序列
%       .groupDelayBpf : BPF滤波器群延迟采样点数
%       .cfgUsed       : 实际生效LFM配置
%   rxFrameRaw : 截取后的帧波形，detected=0时为空[]
%
% 在接收机链路位置：
%   uwacoustic_channel → bpf_bandpass_filter → rxBpf,info → lfm_sync → 帧截取
%
% 发射端LFM固定参数（frameGenerate）：
%   T_lfm   = 0.1;          % LFM持续时间(s)
%   B_lfm   = 5000;         % LFM扫频带宽(Hz)
%   fc      = info.config.centerFrequency; %载波频率
% -------------------------------------------------------------------------
    %% 参数默认与合并校验
if nargin < 2 || isempty(Fs)
        error('lfm_sync:MissingFs','必须传入采样率Fs');
end
if nargin <3 || isempty(info)
        error('lfm_sync:MissingInfo','必须传入bpf_bandpass_filter输出的info结构体');
end
if nargin <4 || isempty(cfg)
        cfg = default_lfm_config();
else
        cfg = merge_lfm_config(default_lfm_config(), cfg);
end
    rxBpf = rxBpf(:);
% 内部直接从info读取
    groupDelayBpf = info.groupDelaySamples;
    fc = info.config.centerFrequency;
    T_lfm = cfg.T_lfm;
    B_lfm = cfg.B_lfm;
    %% 生成本地LFM参考波形（与发射端frameGenerate公式完全一致）
    t_ref = (0:1/Fs:T_lfm - 1/Fs).';
    k_lfm = B_lfm / T_lfm;
    phase_ref = 2*pi * (fc * t_ref + 0.5 * k_lfm * t_ref.^2);
    tapsRefLfm = cos(phase_ref);
    %% 互相关检测 fft快速互相关
    N_rx = length(rxBpf);
    N_ref = length(tapsRefLfm);
    N_fft = 2^nextpow2(N_rx + N_ref -1);
    fft_rx = fft(rxBpf, N_fft);
    fft_ref = fft(flipud(tapsRefLfm), N_fft);
    corrOut = real(ifft(fft_rx .* fft_ref));
    corrOut = corrOut(1:N_rx);
    %% 门限计算：噪声基底×阈值系数
    noiseFloor = median(abs(corrOut).^2);
    threshold = cfg.thresholdCoeff * noiseFloor;
    [peakVal, peakRawIdx] = max(abs(corrOut).^2);
    detected = (peakVal >= threshold);
    %% 补偿BPF群延迟，得到真实帧起始位置
    frameStartRaw = peakRawIdx - N_ref + 1 - groupDelayBpf;
    %frameStartRaw = peakRawIdx - groupDelayBpf;
    frameStartIdx = max(1, frameStartRaw);
    %% 截取帧波形
if detected
    rxFrameRaw = rxBpf(frameStartIdx + groupDelayBpf : end);
else
    rxFrameRaw = [];
end
    %% 输出结构体赋值
    syncResult.detected = detected;
    syncResult.frameStartIdx = frameStartIdx;
    syncResult.peakVal = peakVal;
    syncResult.threshold = threshold;
    infoLfm.tapsRefLfm = tapsRefLfm;
    infoLfm.corrOut = corrOut;
    infoLfm.groupDelayBpf = groupDelayBpf;
    infoLfm.cfgUsed = cfg;
    %% 调试打印
    fprintf('LFM帧同步完成\n');
    fprintf('  LFM参考波形长度：%d 点 (%.3f s)\n',N_ref, T_lfm);
    fprintf('  BPF群延迟：%d 采样点\n',groupDelayBpf);
    fprintf('  互相关峰值：%.2e，检测门限：%.2e\n',peakVal, threshold);
if detected
        fprintf('  >>> LFM同步成功，帧起始索引(rxBpf内)：%d\n',frameStartIdx);
else
        fprintf('  >>> LFM同步失败，未检测到帧头\n');
end
end
%% 子函数：LFM默认配置
function cfg = default_lfm_config()
cfg.T_lfm = 0.1;        % 和frameGenerate T_lfm保持一致
cfg.B_lfm = 5000;       % 和frameGenerate B_lfm保持一致
cfg.thresholdCoeff = 12;% 检测阈值系数，信噪比低可适当调大
end
%% 子函数：配置合并，仅覆写传入字段
function cfgOut = merge_lfm_config(defaultCfg, userCfg)
cfgOut = defaultCfg;
fds = fieldnames(userCfg);
for n = 1:length(fds)
    cfgOut.(fds{n}) = userCfg.(fds{n});
end
end