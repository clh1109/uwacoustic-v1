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
[cfoFineHz,infoFine] = compCfoSync(DDCOUT,Fs,struct('fc',cfgBpf.centerFrequency));
% MODIFIED: 精估输出的是“总频偏”，不是残余频偏；不能再与粗估相加。
% 二维搜索同时给出有效性标志，无效时回退粗估，避免把伪峰应用到整帧。
cfgDoppler = struct();
carrier_freq = cfgBpf.centerFrequency; % 12000 Hz
if isfield(infoFine,'valid') && infoFine.valid
    total_cfo = cfoFineHz;
    cfgDoppler.dopplerFactor = infoFine.dopplerFactor;
else
    total_cfo = cfoHz;
    cfgDoppler.dopplerFactor = 1 + (total_cfo / carrier_freq);
    infoFine.rejectedAsUnreliable = true;
    fprintf('【警告】m 序列精估无效，回退粗 CFO = %.2f Hz\n', cfoHz);
end

%打印盲估结果，看看准不准
fprintf('【盲接收】粗CFO = %.2f Hz, 精估总CFO = %.3f Hz, 采用 alpha = %.8f\n', ...
    cfoHz, cfoFineHz, cfgDoppler.dopplerFactor);

[basebandComp,infoDop] = dopplerCompensate(DDCOUT,Fs,total_cfo,cfgDoppler); %#ok<NASGU>

% 3. DFE 均衡，输出包含 m 序列训练段和数据段的符号序列。
% MODIFIED: 仿真信道提供路径真值时，传入参考信道核用于可逆性验证。
% MODIFIED: 断开 channelInfo 透传，均衡器只使用盲估计结果。
[symEstOut,dfeInfo] = dfe_rls_pll(basebandComp,Fs,imgInfo,infoFsk,infoFine,[]);
dataSyms = symEstOut(dfeInfo.lenTrain+1:end);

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
