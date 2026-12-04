%=========================================================================================================
% 函数名称：下变频DDC
% 功能描述：对接收的实中频信号进行正交下变频并通过低通滤波得到基带I、Q路信号
% 
% 输入参数：
%     rxFrameRaw:LFM同步后输出的中频信号；    Fs：ADC的采样频率；
%     cfgBpf：可选配置结构体。省略或传入 [] 时使用以下默认值：
%    centerFrequency = 12000 Hz  （目标载波中心频率）；signalBandwidth = 4000 Hz   （目标信号占用带宽）
%    guardBandwidth  = 1000 Hz   （每侧保护带）  ；    filterOrder     = 160        （FIR 阶数，必须为偶数）                                                                 
%    compensateGroupDelay = false （是否补偿 FIR 固有延迟）
%
% 输出参数：
%     DDCOUT：完成正交下变频与I、Q两路低通滤波后的复基带信号 I+jQ（已剔除FIR滤波器的启动暂态部分，信号仍携带
% 信道引入的残余CFO频偏） 
%     delayout：返回的DDC采样点时延tau，方便后续处理的对齐（重要）
% 
% 实现原理：
%     对LFM同步后输出的中频信号进行正交下变频，乘以余弦载波后得到含有高频分量的I路信号，乘以正弦载波得到含有
% 高频分量的Q路信号；再分别对两路信号做低通滤波：首先通过I-型线性相位FIR（阶数为偶，冲激响应偶对称）生成低通
% 滤波单位冲激响应，然后对两路含有高频分量的I、Q信号分别做因果滑动卷积得到基带I、Q路信号，再剔除信号初始的暂
% 态部分（前tau个采样点数据）则得到输出DDCOUT复基带信号I+jQ
%=========================================================================================================

function [DDCOUT,delayout] = intermediateF2bb(rxFrameRaw,Fs,cfgBpf)
%对输入信号的检验
rxFrameRaw = rxFrameRaw(:);    %若输入为行向量则强制改为列向量
if ~isreal(rxFrameRaw)      %检验输入信号是否为实信号
    error('intermediateF2bb：输入必须为实中频信号！');
end

%参数说明
if isempty(cfgBpf)
    cfgBpf.signalBandwidth = 4000;     %中频实信号总双边带宽
    cfgBpf.ddcOrder = 128;             %DDC内滤波器阶数
    cfgBpf.centerFrequency = 12000;    %载波中心频率
end  
%手动传入cfgBpf的健壮性检查，防止手动传cfgBpf时漏写其他字段而导致的报错
if ~isfield(cfgBpf,'centerFrequency')
    error('intermediateF2bb：cfgBpf缺失 centerFrequency 字段！');
end
if ~isfield(cfgBpf,'signalBandwidth')
    error('intermediateF2bb：cfgBpf缺失 signalBandwidth 字段！');
end
if ~isfield(cfgBpf,'ddcOrder')
    error('intermediateF2bb：cfgBpf缺失 ddcOrder 字段！');
end
fc = cfgBpf.centerFrequency;   %载波中心频率
order = cfgBpf.ddcOrder;    %低通滤波器的阶数
tau = order/2;     %tau为滤波器的群时延，滤波后的信号前tau个采样点为暂态部分，需要剔除

%参数验证
%判断order是否为偶数，避免错误修改
if mod(order,2) ~= 0
    error('intermediateF2bb：order必须为偶数，保证群时延tau是整数采样点');
end

%判断验证输入信号长度是否足够
if length(rxFrameRaw) <= tau
    error('intermediateF2bb：输入信号过短，不足以裁剪滤波器暂态！');
end

%判断验证fc，Fs输入是否合适
if fc >= Fs/2 || fc<=0
    error('intermediateF2bb：载波频率fc需要满足 0 < fc < Fs/2！');
end

WNBASE = cfgBpf.signalBandwidth/2;     
WN = WNBASE/(Fs/2);    % WN：归一化低通截止频率，采用基带单边带宽WNBASE计算
%判断验证BW，Fs输入是否合适
if WN >= 1 || WN <=0
    error('intermediateF2bb:归一化截止频率非法，请检查Fs，signalBandwidth参数');
end


%生成本地正交载波
N = length(rxFrameRaw);
n = (0:N-1).';
carrierI = cos(2*pi*fc*n/Fs);    %本地余弦载波
carrierQ = sin(2*pi*fc*n/Fs);    %本地正弦载波

%正交混频
mixI = rxFrameRaw.*carrierI;        %正交混频得到含有高频分量的I、Q路信号
mixQ = rxFrameRaw.*carrierQ;

%低通滤波：
%1、生成低通滤波器单位冲激响应
h = fir1(order,WN,'low',hamming(order+1));    % h即为冲激响应（hamming窗长度必须等于滤波器抽头总数 order+1）

%2、含高频分量的I、Q路信号与冲激响应h做因果滑动卷积
Ifilter = filter(h,1,mixI);
Qfilter = filter(h,1,mixQ);
IDDC = Ifilter(tau+1:end);      %剔除前tau个采样点的暂态部分
QDDC = -Qfilter(tau+1:end);  %注意负号，取负操作之后才得到正确Q基带
DDCOUT = IDDC + 1j*QDDC;        %下变频且低通滤波后得到的基带复信号（注：输入信号长度为N,输出长度为N-tau）
delayout = tau;        %返回DDC采样点时延tau，方便后续处理对齐


