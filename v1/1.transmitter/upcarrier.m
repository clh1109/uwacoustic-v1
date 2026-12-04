%=================================================================================
% 函数名称：upcarrier(上变频)
% 功能描述：对基带waveI、waveQ两路信号进行正交上变频，把低频基带信号频谱搬移至高频载波处
% 输入参数：
% waveI，waveQ：QPSK映射后经RRC成形后得到的信号；Fs：系统采样频率；fc：高频载波的频率
% 输出参数：
% upcarrierout：完成上变频后输出的高频时域信号
% 实现原理：采用正交混频，waveI乘以余弦载波、waveQ乘以正弦载波后做差值运算，完成频谱的上搬移
%=================================================================================

function [upcarrierout,Fs,fc] = upcarrier(waveI,waveQ,Fs,fc)
    lenI = length(waveI);
    lenQ = length(waveQ);
    %检测waveI,waveQ长度是否一致
    if lenI ~= lenQ
    error('waveI、waveQ长度不一致');
    end
    %检测fc，Fs参数输入的合理性
    if Fs <= 2*fc
    error('Fs <= 2*fc，违反奈奎斯特，频谱混叠');
    end
    %生成正交载波
    n = 0:lenI-1;    %采样点序号
    cos_carrier = cos(2*pi*fc*n/Fs);    %生成余弦载波
    sin_carrier = sin(2*pi*fc*n/Fs);    %生成正弦载波
    %正交混频实现
    upcarrierout = zeros(lenI,1);
    for k = 0:lenI-1
        upcarrierout(k+1)=waveI(k+1)*cos_carrier(k+1) - waveQ(k+1)*sin_carrier(k+1);
    end
end


    