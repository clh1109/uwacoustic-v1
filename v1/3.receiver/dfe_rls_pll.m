function [symEstOut,dfeInfo]=dfe_rls_pll(basebandComp,Fs,imgInfo,infoFsk,infoFine,~)
%DFE_RLS_PLL 块级稀疏信道估计 DFE + 一阶 DD-PLL（含采样点级 8 相位链式锁定）。
% MODIFIED:
%   1) 保留 WP4 采样点级 8 相位链式锁定与三级回退，并将硬防跑飞限幅放宽为
%      256 采样（且高导频得分时不强制回拉），避免 380 s 长帧残余频偏漂移误复位。
%   2) 将原 128 抽头纯前馈 RLS 替换为“导频稀疏信道估计（覆盖 150 符号 / 25 ms）
%      + 稀疏反馈对消（FBF）+ 块内一阶判决引导锁相环（DD-PLL）”，
%      解决四径 22 ms 10 dB 场景下的线性 FIR 噪声放大、256 导频过拟合与块内相位旋转，
%      同时大幅降低二阶段 Verilog RTL 实现复杂度。

L=infoFine.cfgUsed.L; tapHalf=infoFine.cfgUsed.tap_half; nBlk=imgInfo.nBlk; dataPerBlock=3872;
pilotLen=256; guardLen=192;
if isfield(imgInfo,'blockPilotLen') && imgInfo.blockPilotLen>=1 && imgInfo.blockPilotLen<=256, pilotLen=imgInfo.blockPilotLen; end
if isfield(imgInfo,'blockGuardLen') && imgInfo.blockGuardLen>=1 && imgInfo.blockGuardLen<=256, guardLen=imgInfo.blockGuardLen; end
lfmLen=round(infoFsk.cfgUsed.T_lfm*Fs); baseGuard=round(infoFsk.cfgUsed.T_guard*Fs); fskLen=infoFsk.cfgUsed.numMetaBits*round(Fs/infoFsk.cfgUsed.R_fsk);
mStart=lfmLen+baseGuard+fskLen+baseGuard+1;
mBits=mSequenceGen(infoFine.cfgUsed.M_SEQ_ORDER); train=2*mBits(:)-1; trainLen=numel(train);

% basebandComp 已由 dopplerCompensate 恢复到标称时间轴，此处只做帧级 m 序列局部粗对齐。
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
% 保留 8 倍过采样 matchedFull 供逐块采样点级 8 相位搜索；symbols 仅保留接口兼容。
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
pllPhaseData=zeros(nBlk*dataPerBlock,1); errorMagData=zeros(nBlk*dataPerBlock,1);
sampleStartPerBlock=zeros(nBlk,1);
pilotScorePerBlock=zeros(nBlk,1);
timingDriftPerBlock=zeros(nBlk,1);
timingFallbackFlag=zeros(nBlk,1);
activeTapCountPerBlock=zeros(nBlk,1);

% 稀疏信道估计 DFE + 一阶 DD-PLL 参数。
% maxFeedbackLag=150 符号（25.0 ms @ 6000 sym/s），完整覆盖 22 ms (132 符号) 四径扩展。
maxFeedbackLag=150;
maxActiveFeedbackTaps=10;
sparseFloorThreshold=0.14;
sparseMedianFactor=3.2;
sparseLsReg=1e-2;
pllPropGain=0.015;
pilotPadded=[zeros(maxFeedbackLag,1); pilot];

blockSymbolCount=guardLen+pilotLen+dataPerBlock;
blockSampleSpan=blockSymbolCount*L;
pilotOffsetSamples=guardLen*L;
pilotSampleOffsets=(0:pilotLen-1).'*L;
blockSampleOffsets=(0:blockSymbolCount-1).'*L;
pilotNormRef=norm(pilot);
matchedFullLen=numel(matchedFull);
prevSampleStart=sampleStart;

for blockIndex=1:nBlk
    % WP4 采样域链式 nominalSampleStart 与绝对参考 absoluteNominalSample。
    absoluteNominalSample=sampleStart+(blockIndex-1)*blockSampleSpan;
    if blockIndex==1
        nominalSampleStart=sampleStart;
        searchHalfSamples=16;
    else
        nominalSampleStart=prevSampleStart+blockSampleSpan;
        searchHalfSamples=8;
    end

    [bestSampleStart,bestPilotScore]=dfeSearchSampleStart( ...
        matchedFull,matchedFullLen,nominalSampleStart,searchHalfSamples, ...
        pilotOffsetSamples,pilotSampleOffsets,blockSymbolCount,L,pilot,pilotNormRef);
    fallbackFlagValue=0;

    % 三级回退：仅在低置信度或超过 256 采样硬保护窗时回拉，避免长帧正常漂移被误复位。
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
    if abs(bestSampleStart-absoluteNominalSample)>256 && bestPilotScore<0.5
        bestSampleStart=absoluteNominalSample;
        fallbackFlagValue=3;
    end

    prevSampleStart=bestSampleStart;
    sampleStartPerBlock(blockIndex)=bestSampleStart;
    pilotScorePerBlock(blockIndex)=bestPilotScore;
    timingDriftPerBlock(blockIndex)=bestSampleStart-absoluteNominalSample;
    timingFallbackFlag(blockIndex)=fallbackFlagValue;

    blockEndSample=bestSampleStart+(blockSymbolCount-1)*L;
    if bestSampleStart<1 || blockEndSample>matchedFullLen
        error('dfe_rls_pll:ShortFramedData','第 %d 块样本不足。',blockIndex);
    end
    block=matchedFull(bestSampleStart+blockSampleOffsets);

    % 块头复增益归一化（消除块间平均相位和幅度漂移）。
    blockOffset(blockIndex)=sum(block(guardLen+1:guardLen+pilotLen).*conj(pilot))/(sum(abs(pilot).^2)+eps);
    if abs(blockOffset(blockIndex))<1e-3, blockOffset(blockIndex)=1; end
    block=block/blockOffset(blockIndex);

    % 1) 纯导频区稀疏信道估计（保护前缀为 0，导频段无前块数据串扰）。
    pilotRxSeg=block(guardLen+1:guardLen+pilotLen);
    rawChanEst=zeros(maxFeedbackLag+1,1);
    for lagIdx=0:maxFeedbackLag
        pilotShiftVec=pilotPadded(maxFeedbackLag+1-lagIdx:maxFeedbackLag+pilotLen-lagIdx);
        rawChanEst(lagIdx+1)=(pilotShiftVec'*pilotRxSeg)/(pilotShiftVec'*pilotShiftVec+eps);
    end

    % 自适应稀疏门限：高噪（5 dB）抬高防虚警，四径（-15 dB ≈ 0.178）稳定检出。
    tailMedMag=median(abs(rawChanEst(2:end)));
    adaptTapThresh=max(sparseFloorThreshold, sparseMedianFactor*tailMedMag);
    candFbLags=find(abs(rawChanEst(2:end))>=adaptTapThresh);
    if numel(candFbLags)>maxActiveFeedbackTaps
        [~,sortOrder]=sort(abs(rawChanEst(candFbLags+1)),'descend');
        candFbLags=sort(candFbLags(sortOrder(1:maxActiveFeedbackTaps)));
    end
    activeTapIndices=[1; candFbLags(:)+1];
    activeTapCountPerBlock(blockIndex)=numel(candFbLags);

    % 对活跃抽头做极小规模最小二乘精修（K <= 11，避免 128 阶过拟合）。
    numActiveTaps=numel(activeTapIndices);
    designMat=zeros(pilotLen,numActiveTaps);
    for colIdx=1:numActiveTaps
        lagVal=activeTapIndices(colIdx)-1;
        designMat(:,colIdx)=pilotPadded(maxFeedbackLag+1-lagVal:maxFeedbackLag+pilotLen-lagVal);
    end
    activeTapWeights=(designMat'*designMat+sparseLsReg*eye(numActiveTaps))\(designMat'*pilotRxSeg);

    mainTapGain=activeTapWeights(1);
    if abs(mainTapGain)<1e-3, mainTapGain=1; end
    fbTapLags=activeTapIndices(2:end)-1;
    fbTapWeights=activeTapWeights(2:end);

    % 记录导频段拟合残差，供诊断与性能评估使用。
    pilotResidual=pilotRxSeg-designMat*activeTapWeights;
    blockError(blockIndex)=mean(abs(pilotResidual))/max(abs(mainTapGain),1e-3);

    % 2) 数据段稀疏反馈对消（FBF）+ 一阶 DD-PLL 相位跟踪。
    fbDelayLine=flipud(pilot(pilotLen-maxFeedbackLag+1:pilotLen));
    equalizedBlock=zeros(dataPerBlock,1);
    blkPllPhase=zeros(dataPerBlock,1);
    blkErrMag=zeros(dataPerBlock,1);
    pllState=0;
    invMainTap=1/mainTapGain;
    hasFeedbackTaps=~isempty(fbTapLags);

    for k=1:dataPerBlock
        rxSymSample=block(guardLen+pilotLen+k);
        if hasFeedbackTaps
            isiCancel=sum(fbTapWeights.*fbDelayLine(fbTapLags));
            eqRaw=(rxSymSample-isiCancel)*invMainTap;
        else
            eqRaw=rxSymSample*invMainTap;
        end
        phaseDerot=exp(-1j*pllState);
        estimate=eqRaw*phaseDerot;
        equalizedBlock(k)=estimate;
        decision=(2*(real(estimate)>=0)-1)/sqrt(2)+1j*(2*(imag(estimate)>=0)-1)/sqrt(2);
        blkErrMag(k)=abs(decision-estimate);
        phaseErr=imag(estimate*conj(decision));
        pllState=pllState+pllPropGain*phaseErr;
        blkPllPhase(k)=pllState;

        fbDelayLine(2:end)=fbDelayLine(1:end-1);
        fbDelayLine(1)=decision*exp(1j*pllState);
    end

    blkWriteRange=(blockIndex-1)*dataPerBlock+1:blockIndex*dataPerBlock;
    dataOut(blkWriteRange)=equalizedBlock;
    pllPhaseData(blkWriteRange)=blkPllPhase;
    errorMagData(blkWriteRange)=blkErrMag;
end

symEstOut=[train;dataOut];
dfeInfo=struct('errorMag',[zeros(trainLen,1);errorMagData],'pllPhase',[zeros(trainLen,1);pllPhaseData], ...
    'lenTrain',trainLen,'lenData',nBlk*dataPerBlock,'blockPilotLen',pilotLen,'blockGuardLen',guardLen, ...
    'blockGain',blockOffset,'blockError',blockError,'equalizedData',dataOut,'sampledSymbols',symbols, ...
    'sampleStartPerBlock',sampleStartPerBlock,'pilotScorePerBlock',pilotScorePerBlock, ...
    'timingDriftPerBlock',timingDriftPerBlock,'timingFallbackFlag',timingFallbackFlag, ...
    'activeTapCountPerBlock',activeTapCountPerBlock,'maxFeedbackLag',maxFeedbackLag, ...
    'sampleStride',L,'blockSampleSpan',blockSampleSpan);

figure('Name','DFE 性能评估','Position',[100,100,1000,400]);
subplot(1,3,1); plot(blockError,'b.-'); title('逐块导频拟合误差'); grid on;
subplot(1,3,2); plot(dataOut,'k.','MarkerSize',1); title('稀疏 DFE+PLL 均衡 QPSK 星座图'); axis([-2 2 -2 2]); axis square; grid on;
subplot(1,3,3); plot(abs(blockOffset),'g.-'); title('逐块复增益'); grid on;

fallbackCount=sum(timingFallbackFlag>0);
fprintf('块级稀疏 DFE+PLL 均衡完成：%d 块，导频 %d，保护前缀 %d；平均活跃反馈径 %.1f，回退 %d 块，定时漂移 [%+d, %+d] 采样。\n', ...
    nBlk,pilotLen,guardLen,mean(activeTapCountPerBlock),fallbackCount,min(timingDriftPerBlock),max(timingDriftPerBlock));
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
