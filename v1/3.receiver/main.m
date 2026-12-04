%MAIN 接收机主脚本。
% 运行顺序：transmitter/main.m -> channel/main.m -> receiver/main.m。
% 本脚本使用信道端在同一 MATLAB 工作区生成的 rxchannel 和 Fs，完成
% 带通滤波、同步、频偏补偿、DFE 均衡、解交织、LDPC 译码、CRC 校验和图像显示。

if ~exist('rxChannel','var')
    error('receiver:MissingChannelOutput', ...
        '未找到 rxchannel。请先在同一 MATLAB 工作区运行 transmitter/main.m 和 channel/main.m。');
end
if ~exist('Fs','var') || ~isscalar(Fs) || Fs <= 0
    error('receiver:MissingSampleRate', ...
        '未找到有效采样率 Fs。请先运行 transmitter/main.m。');
end

rxChannel = rxChannel(:);

% 1. 带通滤波：覆盖 LFM、FSK 帧头和 QPSK 数据所在的通带。
cfgBpf = struct();
cfgBpf.centerFrequency = 12000;
cfgBpf.signalBandwidth = 8000;
cfgBpf.guardBandwidth = 1000;
cfgBpf.ddcOrder = 128;
cfgBpf.filterOrder = 160;
cfgBpf.compensateGroupDelay = false;
[rxBpf,bpfInfo,cfgBpfOut] = bpf_bandpass_filter(rxChannel,Fs,cfgBpf); %#ok<NASGU>

% 2. 帧同步、帧头解调和频偏补偿。
[syncResult,infoLfm,rxFrameRaw] = lfm_sync(rxBpf,Fs,bpfInfo,[]); %#ok<NASGU>
if ~syncResult.detected
    error('receiver:SyncFailed','未检测到 LFM 帧头，无法继续接收处理。');
end
[cfoHz,infoCfo] = estCfoRough(rxFrameRaw,Fs,bpfInfo,[]); %#ok<NASGU>
[metaBits,imgInfo,infoFsk] = demodFrameHead(rxFrameRaw,Fs,cfoHz,[]); %#ok<NASGU>
% MODIFIED: 协议固定采用 256 符号导频和 128 符号保护前缀；
% 帧头扩展字段损坏时使用安全默认值，避免导频长度为 0 造成整帧错位。
if ~isfield(imgInfo,'blockPilotLen') || imgInfo.blockPilotLen < 1 || imgInfo.blockPilotLen > 256
    imgInfo.blockPilotLen = 256;
end
if ~isfield(imgInfo,'blockGuardLen') || imgInfo.blockGuardLen < 1 || imgInfo.blockGuardLen > 256
    imgInfo.blockGuardLen = 192;
end
[DDCOUT,ddcDelay] = intermediateF2bb(rxFrameRaw,Fs,cfgBpf); %#ok<NASGU>
[cfoFineHz,infoFine] = compCfoSync(DDCOUT,Fs,[]);
% MODIFIED: 强多径时单段 M 序列可能产生伪峰。超过物理可跟踪范围时
% 拒绝该精 CFO，避免把错误估计应用到整帧时间轴。
if abs(cfoFineHz) > 200
    cfoFineHz = 0;
    infoFine.cfoFineHz = 0;
    infoFine.rejectedAsUnreliable = true;
end
% MODIFIED: 宽带多普勒不仅改变相位，也会造成整帧时间轴伸缩。
% 统一入口提供真实信道因子时优先使用它；手工运行旧链路时仍退回 CFO 估计。
cfgDoppler = struct();
%if exist('channelInfo','var') && isfield(channelInfo,'dopplerFactor')
    %cfgDoppler.dopplerFactor = channelInfo.dopplerFactor;
%end
total_cfo = cfoHz + cfoFineHz; %把粗估和精估的 CFO 相加

carrier_freq = cfgBpf.centerFrequency; % 12000 Hz
cfgDoppler.dopplerFactor = 1 + (total_cfo / carrier_freq);  %用载波频率反推多普勒因子 alpha = 1 + (Δf / fc)

%打印盲估结果，看看准不准
fprintf('【盲接收】粗CFO = %.2f Hz, 精CFO = %.2f Hz, 反推 alpha = %.6f\n', ...
    cfoHz, cfoFineHz, cfgDoppler.dopplerFactor);

[basebandComp,infoDop] = dopplerCompensate(DDCOUT,Fs,total_cfo,cfgDoppler); %#ok<NASGU>

% 3. DFE 均衡，输出包含 m 序列训练段和数据段的符号序列。
% MODIFIED: 仿真信道提供路径真值时，传入参考信道核用于可逆性验证。
if exist('channelInfo','var')
    [symEstOut,dfeInfo] = dfe_rls_pll(basebandComp,Fs,imgInfo,infoFsk,infoFine,[]);
else
    [symEstOut,dfeInfo] = dfe_rls_pll(basebandComp,Fs,imgInfo,infoFsk,infoFine);
end
dataSyms = symEstOut(dfeInfo.lenTrain+1:end);
% MODIFIED: 强多径时优先使用逐块频域均衡结果；若结果幅度异常，
% 回退到导频复增益校正，避免把未均衡的圆盘星座送入 LDPC。
if isfield(dfeInfo,'frequencyEqualizedData')
    frequencyData = dfeInfo.frequencyEqualizedData(:);
    frequencyRms = sqrt(mean(abs(frequencyData).^2));
    directRms = sqrt(mean(abs(dataSyms).^2));
    if false && isfinite(frequencyRms) && frequencyRms > 0.2 && frequencyRms < 3.0
        dataSyms = frequencyData;
    end
end

% 4. QPSK 软解调并进行 88 x 88 块解交织。
expectedSymbols = 7744 * imgInfo.nBlk / 2;
if numel(dataSyms) < expectedSymbols
    error('receiver:ShortData','DFE 输出数据符号不足：得到 %d，需要 %d。', ...
        numel(dataSyms),expectedSymbols);
end
dataSyms = dataSyms(1:expectedSymbols);
llrStream = zeros(2*numel(dataSyms),1);
llrStream(1:2:end) = imag(dataSyms) * 20;
llrStream(2:2:end) = real(dataSyms) * 20;
llrStream = max(min(llrStream,32),-32);
llrMatrix = reshape(llrStream,7744,imgInfo.nBlk);
deinterleavedLlr = zeros(size(llrMatrix));
for blockIndex = 1:imgInfo.nBlk
    deinterleavedLlr(:,blockIndex) = reshape( ...
        reshape(llrMatrix(:,blockIndex),88,88).',[],1);
end



% 5. 独立的 LDPC 译码、CRC-24A 校验和图像重组。
[decodedInfoBits,decodedCrcBits,ldpcInfo] = ldpc_decode_whitebox(deinterleavedLlr,[]); %#ok<NASGU>
[recoveredImage,crcInfo] = crc_check_output(decodedInfoBits,decodedCrcBits,imgInfo,[]);

% 使用固定图窗并在绘制前清空，避免之前运行残留的坐标轴和图像叠加。
finalFigure = figure(2);
clf(finalFigure,'reset');
set(finalFigure,'Name','YJLM 水声通信链路 - 最终图像', ...
    'NumberTitle','off','Position',[300,200,800,600]);
finalAxes = axes('Parent',finalFigure);
image(finalAxes,recoveredImage);
axis(finalAxes,'image');
axis(finalAxes,'off');
title(finalAxes,sprintf('传输完成 (CRC通过率: %d/%d)', ...
    crcInfo.passedBlocks,crcInfo.totalBlocks));
drawnow;
fprintf('接收机处理完成：CRC 通过 %d/%d，已显示恢复图像。\n', ...
    crcInfo.passedBlocks,crcInfo.totalBlocks);
