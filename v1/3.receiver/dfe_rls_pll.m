function [symEstOut,dfeInfo]=dfe_rls_pll(basebandComp,Fs,imgInfo,infoFsk,infoFine,~)
%DFE_RLS_PLL 块级导频训练 NLMS 前馈均衡器。
% MODIFIED: 重写接收均衡核心。每个 LDPC 块独立训练，避免长帧误差传播。
L=infoFine.cfgUsed.L; tapHalf=infoFine.cfgUsed.tap_half; nBlk=imgInfo.nBlk; dataPerBlock=3872;
pilotLen=256; guardLen=192;
if isfield(imgInfo,'blockPilotLen') && imgInfo.blockPilotLen>=1 && imgInfo.blockPilotLen<=256, pilotLen=imgInfo.blockPilotLen; end
if isfield(imgInfo,'blockGuardLen') && imgInfo.blockGuardLen>=1 && imgInfo.blockGuardLen<=256, guardLen=imgInfo.blockGuardLen; end
lfmLen=round(infoFsk.cfgUsed.T_lfm*Fs); baseGuard=round(infoFsk.cfgUsed.T_guard*Fs); fskLen=infoFsk.cfgUsed.numMetaBits*round(Fs/infoFsk.cfgUsed.R_fsk);
mStart=lfmLen+baseGuard+fskLen+baseGuard+1;
mBits=mSequenceGen(infoFine.cfgUsed.M_SEQ_ORDER); train=2*mBits(:)-1; trainLen=numel(train);

% MODIFIED: basebandComp 已由 dopplerCompensate 恢复到标称时间轴，
% mStart 不能再乘/除 alpha（否则会人为引入上百点二次错位）。
% 这里只用局部 m 序列相关锁定 LFM 切片残留的 ±64 点固定偏移。
trainOffset=(0:trainLen-1).'*L+tapHalf;
searchHalf=64; bestShift=0; bestTrainScore=-inf;
for shift=-searchHalf:searchHalf
    idx=mStart+shift+trainOffset;
    if idx(1)<1 || idx(end)>numel(basebandComp), continue; end
    seg=basebandComp(idx);
    score=abs(sum(seg.*conj(train)));
    if score>bestTrainScore, bestTrainScore=score; bestShift=shift; end
end
mStart=mStart+bestShift;
payload=basebandComp(mStart:end);

% RRC 匹配滤波器。
alpha=.25; rrc=zeros(1,2*tapHalf+1);
for n=1:numel(rrc)
    tau=(-tapHalf+n-1)/L;
    if tau==0, rrc(n)=1-alpha+4*alpha/pi;
    elseif abs(tau)==1/(4*alpha), rrc(n)=alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*alpha))+(1-2/pi)*cos(pi/(4*alpha)));
    else, p=pi*tau; rrc(n)=(sin(p*(1-alpha))+4*alpha*tau*cos(p*(1+alpha)))/(p*(1-(4*alpha*tau)^2)); end
end
rrc=rrc/max(abs(rrc)); matched=conv(payload,rrc,'same');
sampleStart=tapHalf+1+trainLen*L+2*tapHalf; symbols=matched(sampleStart:L:end);

% 与发射端一致的伪随机 QPSK 导频。
pilotBits=mSequenceGen(10); pilot=zeros(pilotLen,1);
for p=1:pilotLen
    q=mod(2*pilotBits(mod(2*p-2,numel(pilotBits))+1)+pilotBits(mod(2*p-1,numel(pilotBits))+1),4);
    pilot(p)=exp(1j*(pi/4+q*pi/2));
end

dataOut=zeros(nBlk*dataPerBlock,1); blockOffset=zeros(nBlk,1); blockError=zeros(nBlk,1);
% MODIFIED: 标准复数 RLS 训练，增强长多径收敛能力。
equalizerTaps=128; forgettingFactor=.998; covarianceLoad=.01; dataStep=.005;
prevBlockStart=0;
for blockIndex=1:nBlk
    % MODIFIED: 块间链式递推。alpha 误差 1e-4 时帧尾累计漂移可达
    % 1800 点，绝对 nominal 会越搜越偏；以上一块锁定位置为基准，
    % 单块漂移 < 0.5 符号，searchRadius=32 足够覆盖。
    if blockIndex==1
        nominal=1;
    else
        nominal=prevBlockStart+guardLen+pilotLen+dataPerBlock;
    end
    searchRadius=32; bestScore=-inf; blockStart=nominal;
    % MODIFIED: 只在小范围内搜索，防止数据随机相关峰替代真实导频。
    lo=max(1,nominal-searchRadius);
    hi=min(numel(symbols)-guardLen-pilotLen-dataPerBlock+1,nominal+searchRadius);
    for candidate=lo:hi
        candidatePilot=symbols(candidate+guardLen:candidate+guardLen+pilotLen-1);
        score=abs(sum(candidatePilot.*conj(pilot)))/(norm(candidatePilot)*norm(pilot)+eps);
        score=score*exp(-abs(candidate-nominal)/16);
        if score>bestScore, bestScore=score; blockStart=candidate; end
    end
    prevBlockStart=blockStart;
    blockEnd=blockStart+guardLen+pilotLen+dataPerBlock-1;
    if blockEnd>numel(symbols), error('dfe_rls_pll:ShortFramedData','第 %d 块样本不足。',blockIndex); end
    block=symbols(blockStart:blockEnd);
    % MODIFIED: 删除 channelInfo Oracle 分支，均衡器只使用盲估计结果。
    % MODIFIED: 导频校正块的整体时延和相位，只用于初始化均衡器尺度。
    blockOffset(blockIndex)=sum(block(guardLen+1:guardLen+pilotLen).*conj(pilot))/(sum(abs(pilot).^2)+eps);
    if abs(blockOffset(blockIndex))<1e-3, blockOffset(blockIndex)=1; end
    block=block/blockOffset(blockIndex);
    equalizer=zeros(equalizerTaps,1); inputRegister=zeros(equalizerTaps,1); inverseCovariance=eye(equalizerTaps)/covarianceLoad;
    pilotError=zeros(pilotLen,1);
    % 训练阶段：已知导频驱动 NLMS。
    for k=1:guardLen+pilotLen
        inputRegister(2:end)=inputRegister(1:end-1); inputRegister(1)=block(k);
        if k<=guardLen, continue; end
        pilotIndex=k-guardLen; estimate=equalizer'*inputRegister; errorValue=pilot(pilotIndex)-estimate;
        gainVector=inverseCovariance*inputRegister/(forgettingFactor+inputRegister'*inverseCovariance*inputRegister);
        equalizer=equalizer+gainVector*conj(errorValue);
        inverseCovariance=(inverseCovariance-gainVector*(inputRegister'*inverseCovariance))/forgettingFactor;
        pilotError(pilotIndex)=abs(errorValue);
    end
    % 数据阶段：使用训练好的均衡器并以低步长判决引导跟踪慢变信道。
    equalizedBlock=zeros(dataPerBlock,1);
    for k=1:dataPerBlock
        inputRegister(2:end)=inputRegister(1:end-1); inputRegister(1)=block(guardLen+pilotLen+k);
        estimate=equalizer'*inputRegister; equalizedBlock(k)=estimate;
        decision=(2*(real(estimate)>=0)-1)/sqrt(2)+1j*(2*(imag(estimate)>=0)-1)/sqrt(2);
        errorValue=decision-estimate; normalizer=inputRegister'*inputRegister+1e-5;
        if abs(estimate)>0.25
            equalizer=equalizer+dataStep*inputRegister*conj(errorValue)/normalizer;
        end
    end
    dataOut((blockIndex-1)*dataPerBlock+1:blockIndex*dataPerBlock)=equalizedBlock;
    blockError(blockIndex)=mean(pilotError(max(1,round(.5*pilotLen)):end));
end

% MODIFIED: 删除 channelInfo 参考信道均衡分支，避免白盒偷窥。
symEstOut=[train;dataOut];
dfeInfo=struct('errorMag',zeros(trainLen+nBlk*dataPerBlock,1),'pllPhase',zeros(trainLen+nBlk*dataPerBlock,1), ...
    'lenTrain',trainLen,'lenData',nBlk*dataPerBlock,'blockPilotLen',pilotLen,'blockGuardLen',guardLen, ...
    'blockGain',blockOffset,'blockError',blockError,'equalizedData',dataOut,'sampledSymbols',symbols);
% MODIFIED: 诊断图显示每块训练误差和均衡后星座。
figure('Name','DFE 性能评估','Position',[100,100,1000,400]);
subplot(1,3,1); plot(blockError,'b.-'); title('逐块导频训练误差'); grid on;
subplot(1,3,2); plot(dataOut,'k.','MarkerSize',1); title('NLMS 均衡 QPSK 星座图'); axis([-2 2 -2 2]); axis square; grid on;
subplot(1,3,3); plot(abs(blockOffset),'g.-'); title('逐块复增益'); grid on;
fprintf('块级 NLMS 均衡完成：%d 块，导频 %d，保护前缀 %d。\n',nBlk,pilotLen,guardLen);
end
