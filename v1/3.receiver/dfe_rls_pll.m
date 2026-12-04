function [symEstOut,dfeInfo]=dfe_rls_pll(basebandComp,Fs,imgInfo,infoFsk,infoFine,~)
%DFE_RLS_PLL 块级导频训练 NLMS 前馈均衡器（含采样点级 8 相位链式锁定）。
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
% 此处局部 m 序列锁定只做帧级粗对齐，各数据块的亚符号采样相位由后续逐块 8 相位搜索决定。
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
% MODIFIED (WP4 S1): 保留 8 倍过采样 matchedFull 供逐块采样点级 8 相位搜索；
% 保留 symbols 仅用于 dfeInfo.sampledSymbols 兼容与对照，不参与均衡。
sampleStart=tapHalf+1+trainLen*L+2*tapHalf;
matchedFull=matched(:);
symbols=matchedFull(sampleStart:L:end);

% 与发射端一致的伪随机 QPSK 导频。
pilotBits=mSequenceGen(10); pilot=zeros(pilotLen,1);
for p=1:pilotLen
    q=mod(2*pilotBits(mod(2*p-2,numel(pilotBits))+1)+pilotBits(mod(2*p-1,numel(pilotBits))+1),4);
    pilot(p)=exp(1j*(pi/4+q*pi/2));
end

dataOut=zeros(nBlk*dataPerBlock,1); blockOffset=zeros(nBlk,1); blockError=zeros(nBlk,1);
% MODIFIED (WP4 S2): 预分配采样点级定时跟踪诊断数组。
sampleStartPerBlock=zeros(nBlk,1);
pilotScorePerBlock=zeros(nBlk,1);
timingDriftPerBlock=zeros(nBlk,1);
timingFallbackFlag=zeros(nBlk,1);

% MODIFIED: 标准复数 RLS 训练，增强长多径收敛能力。
equalizerTaps=128; forgettingFactor=.998; covarianceLoad=.01; dataStep=.005;
% MODIFIED (WP4 S3): 采样域块跨度与链式起点状态。
blockSymbolCount=guardLen+pilotLen+dataPerBlock;
blockSampleSpan=blockSymbolCount*L;
pilotOffsetSamples=guardLen*L;
pilotSampleOffsets=(0:pilotLen-1).'*L;
blockSampleOffsets=(0:blockSymbolCount-1).'*L;
pilotNormRef=norm(pilot);
matchedFullLen=numel(matchedFull);
prevSampleStart=sampleStart;

for blockIndex=1:nBlk
    % MODIFIED (WP4 S4): 采样域链式 nominalSampleStart 与绝对参考 absoluteNominalSample。
    absoluteNominalSample=sampleStart+(blockIndex-1)*blockSampleSpan;
    if blockIndex==1
        nominalSampleStart=sampleStart;
        searchHalfSamples=16;
    else
        nominalSampleStart=prevSampleStart+blockSampleSpan;
        searchHalfSamples=8;
    end

    % MODIFIED (WP4 S5): 采样点逐点搜索（按 |d| 递增遍历: 0,+1,-1,+2,-2,...），
    % 选导频归一化相关加 5% 距离惩罚最优的 8 相位之一。
    [bestSampleStart,bestPilotScore]=dfeSearchSampleStart( ...
        matchedFull,matchedFullLen,nominalSampleStart,searchHalfSamples, ...
        pilotOffsetSamples,pilotSampleOffsets,blockSymbolCount,L,pilot,pilotNormRef);
    fallbackFlagValue=0;

    % MODIFIED (WP4 S6): 三级回退 + 128 采样防跑飞。
    if bestPilotScore<0.5
        [fallbackSampleStart,fallbackPilotScore]=dfeSearchSampleStart( ...
            matchedFull,matchedFullLen,absoluteNominalSample,16, ...
            pilotOffsetSamples,pilotSampleOffsets,blockSymbolCount,L,pilot,pilotNormRef);
        fallbackFlagValue=1;
        if fallbackPilotScore>bestPilotScore
            bestSampleStart=fallbackSampleStart;
            bestPilotScore=fallbackPilotScore;
        end
    end
    if bestPilotScore<0.35
        bestSampleStart=nominalSampleStart;
        fallbackFlagValue=2;
    end
    if abs(bestSampleStart-absoluteNominalSample)>128
        bestSampleStart=absoluteNominalSample;
        fallbackFlagValue=3;
    end

    % MODIFIED (WP4 S7): 更新链式起点并记录逐块定时诊断。
    prevSampleStart=bestSampleStart;
    sampleStartPerBlock(blockIndex)=bestSampleStart;
    pilotScorePerBlock(blockIndex)=bestPilotScore;
    timingDriftPerBlock(blockIndex)=bestSampleStart-absoluteNominalSample;
    timingFallbackFlag(blockIndex)=fallbackFlagValue;

    % MODIFIED (WP4 S8): 采样域块尾边界检查与按 L=8 抽取本块符号。
    blockEndSample=bestSampleStart+(blockSymbolCount-1)*L;
    if bestSampleStart<1 || blockEndSample>matchedFullLen
        error('dfe_rls_pll:ShortFramedData','第 %d 块样本不足。',blockIndex);
    end
    block=matchedFull(bestSampleStart+blockSampleOffsets);

    % MODIFIED: 删除 channelInfo Oracle 分支，均衡器只使用盲估计结果。
    % MODIFIED: 导频校正块的整体时延和相位，只用于初始化均衡器尺度。
    blockOffset(blockIndex)=sum(block(guardLen+1:guardLen+pilotLen).*conj(pilot))/(sum(abs(pilot).^2)+eps);
    if abs(blockOffset(blockIndex))<1e-3, blockOffset(blockIndex)=1; end
    block=block/blockOffset(blockIndex);
    equalizer=zeros(equalizerTaps,1); inputRegister=zeros(equalizerTaps,1); inverseCovariance=eye(equalizerTaps)/covarianceLoad;
    pilotError=zeros(pilotLen,1);
    % 训练阶段：已知导频驱动 RLS。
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
% MODIFIED (WP4 S10): 保持原有字段语义不变，新增采样点级定时跟踪诊断字段。
dfeInfo=struct('errorMag',zeros(trainLen+nBlk*dataPerBlock,1),'pllPhase',zeros(trainLen+nBlk*dataPerBlock,1), ...
    'lenTrain',trainLen,'lenData',nBlk*dataPerBlock,'blockPilotLen',pilotLen,'blockGuardLen',guardLen, ...
    'blockGain',blockOffset,'blockError',blockError,'equalizedData',dataOut,'sampledSymbols',symbols, ...
    'sampleStartPerBlock',sampleStartPerBlock,'pilotScorePerBlock',pilotScorePerBlock, ...
    'timingDriftPerBlock',timingDriftPerBlock,'timingFallbackFlag',timingFallbackFlag, ...
    'sampleStride',L,'blockSampleSpan',blockSampleSpan);
% MODIFIED: 诊断图显示每块训练误差和均衡后星座。
figure('Name','DFE 性能评估','Position',[100,100,1000,400]);
subplot(1,3,1); plot(blockError,'b.-'); title('逐块导频训练误差'); grid on;
subplot(1,3,2); plot(dataOut,'k.','MarkerSize',1); title('NLMS 均衡 QPSK 星座图'); axis([-2 2 -2 2]); axis square; grid on;
subplot(1,3,3); plot(abs(blockOffset),'g.-'); title('逐块复增益'); grid on;
% MODIFIED (WP4 S11): 打印回退块数与采样点漂移范围。
fallbackCount=sum(timingFallbackFlag>0);
fprintf('块级 NLMS 均衡完成：%d 块，导频 %d，保护前缀 %d；回退 %d 块，定时漂移 [%+d, %+d] 采样。\n', ...
    nBlk,pilotLen,guardLen,fallbackCount,min(timingDriftPerBlock),max(timingDriftPerBlock));
end

function [bestStartOut,bestScoreOut]=dfeSearchSampleStart( ...
    matchedBuf,matchedBufLen,centerSample,halfWin,pilotOffsetSmp,pilotOffsetsVec,blkSymCnt,strideL,pilotRef,pilotRefNorm)
% 按 |d| 递增顺序（0, +1, -1, +2, -2, ...）搜索采样点级块起点。
bestStartOut=centerSample;
bestScoreOut=-inf;
maxValidStart=matchedBufLen-(blkSymCnt-1)*strideL;
offsetOrder=zeros(1,2*halfWin+1);
offsetOrder(1)=0;
writePos=2;
for stepDist=1:halfWin
    offsetOrder(writePos)=stepDist;
    offsetOrder(writePos+1)=-stepDist;
    writePos=writePos+2;
end
for orderIdx=1:numel(offsetOrder)
    deltaSmp=offsetOrder(orderIdx);
    candSampleStart=centerSample+deltaSmp;
    if candSampleStart<1 || candSampleStart>maxValidStart
        continue;
    end
    candPilotSeg=matchedBuf(candSampleStart+pilotOffsetSmp+pilotOffsetsVec);
    candRho=abs(sum(candPilotSeg.*conj(pilotRef)))/(norm(candPilotSeg)*pilotRefNorm+eps);
    candScore=candRho*(1-0.05*abs(deltaSmp)/halfWin);
    if candScore>bestScoreOut
        bestScoreOut=candScore;
        bestStartOut=candSampleStart;
    end
end
end
