% WP6 诊断二：验证帧起点偏移假设
% 对每个速度，在 +-400 采样内搜索解线频起点，用「谱峰尖锐度」判优，
% 看最佳起点与 0 的偏差，以及补偿后的拍频是否回到 fc*(alpha-1)。
scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '1.transmitter')));
run(fullfile(v1Root, '1.transmitter', 'main.m'));

scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '2.channel')));
addpath(genpath(fullfile(v1Root, '3.receiver')));

fc = 12000; B = 5000; T = 0.1; lfmLen = 4800;
tt = (0:lfmLen-1).' / Fs;
refPhase = 2*pi*(fc*tt + 0.5*(B/T)*tt.^2);

for velVal = [0, 1.0, 3.0, -3.0]
    cfgChannel = default_uwacoustic_config(Fs);
    cfgChannel.profileOverrides = struct('snrDb', 40, 'relativeVelocity', velVal, ...
        'pathDelays', 0, 'pathGainsDb', 0, 'pathPhases', 0);
    cfgChannel.randomSeed = 1;
    [rxChannel, ~] = uwacoustic_channel(txFrame, Fs, cfgChannel);
    cfgBpf = struct('centerFrequency', 12000, 'signalBandwidth', 8000, ...
        'guardBandwidth', 1000, 'ddcOrder', 128, 'filterOrder', 160, ...
        'compensateGroupDelay', false);
    [rxBpf, bpfInfo] = bpf_bandpass_filter(rxChannel, Fs, cfgBpf);
    evalc('[syncResult, infoLfm, rxFrameRaw] = lfm_sync(rxBpf, Fs, bpfInfo, []);');

    bestSharp = -inf; bestLag = 0; bestCfo = 0;
    lagRange = -400:400;
    sharpVec = zeros(size(lagRange));
    for q = 1:numel(lagRange)
        lagVal = lagRange(q);
        segStart = 1 + lagVal;
        if segStart < 1 || segStart + lfmLen - 1 > numel(rxFrameRaw), continue; end
        seg = rxFrameRaw(segStart:segStart+lfmLen-1);
        X = fft(seg); hh = ones(lfmLen,1); hh(2:lfmLen/2) = 2; hh(lfmLen/2+2:lfmLen) = 0;
        ana = ifft(X .* hh);
        beatSpec = abs(fft(ana .* exp(-1j*refPhase)));
        sharpVal = max(beatSpec) / (median(beatSpec) + eps);
        sharpVec(q) = sharpVal;
        if sharpVal > bestSharp
            bestSharp = sharpVal;
            bestLag = lagVal;
            [~, pkIdx] = max(beatSpec);
            cfoBin = (pkIdx - 1) * Fs / lfmLen;
            if cfoBin > Fs/2, cfoBin = cfoBin - Fs; end
            bestCfo = cfoBin;
        end
    end

    fprintf('\n===== v = %+.1f m/s =====\n', velVal);
    fprintf('  最佳起点偏移 %+d 采样；尖锐度 %.1f；该点 cfo = %.1f Hz；真值 %.1f Hz\n', ...
        bestLag, bestSharp, bestCfo, 12000*velVal/1500);
    fprintf('  尖锐度 @lag=0 : %.1f\n', sharpVec(lagRange == 0));
    [peakSharp, peakPos] = max(sharpVec);
    fprintf('  尖锐度峰值 %.1f @ lag %+d\n', peakSharp, lagRange(peakPos));
end
