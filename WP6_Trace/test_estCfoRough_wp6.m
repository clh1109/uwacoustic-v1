% WP6 粗估 A/B 对比：旧版 estCfoRough_baseline vs 新版 estCfoRough
% 只跑 发射 -> 信道 -> BPF -> LFM同步 -> 粗估，不进后续链路。
scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '1.transmitter')));
run(fullfile(v1Root, '1.transmitter', 'main.m'));

scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '2.channel')));
addpath(genpath(fullfile(v1Root, '3.receiver')));
addpath(scriptDir);

testList = [ ...
    40, 0.0; ...
    40, 1.0; ...
    40, 3.0; ...
    40, -3.0; ...
    20, 3.0; ...
    5,  0.0];

fprintf('\n================ WP6 粗估 A/B 对比 ================\n');
fprintf('%-5s %-7s %9s %9s %9s %9s %9s %9s\n', ...
    'SNR', 'v(m/s)', '真值', '旧版', '新版', '旧误差', '新误差', '起点偏差');
for t = 1:size(testList, 1)
    snrVal = testList(t, 1);
    velVal = testList(t, 2);

    cfgChannel = default_uwacoustic_config(Fs);
    cfgChannel.profileOverrides = struct( ...
        'snrDb', snrVal, ...
        'relativeVelocity', velVal, ...
        'pathDelays', 0, ...
        'pathGainsDb', 0, ...
        'pathPhases', 0);
    cfgChannel.randomSeed = 1;
    [rxChannel, ~] = uwacoustic_channel(txFrame, Fs, cfgChannel);

    cfgBpf = struct();
    cfgBpf.centerFrequency = 12000;
    cfgBpf.signalBandwidth = 8000;
    cfgBpf.guardBandwidth = 1000;
    cfgBpf.ddcOrder = 128;
    cfgBpf.filterOrder = 160;
    cfgBpf.compensateGroupDelay = false;
    [rxBpf, bpfInfo] = bpf_bandpass_filter(rxChannel, Fs, cfgBpf);

    evalc('[syncResult, infoLfm, rxFrameRaw] = lfm_sync(rxBpf, Fs, bpfInfo, []);');
    if ~syncResult.detected
        fprintf('%-5g %-7g  LFM 同步失败\n', snrVal, velVal);
        continue;
    end

    evalc('[cfoOld, ~] = estCfoRough_baseline(rxFrameRaw, Fs, bpfInfo, []);');
    evalc('[cfoNew, infoNew] = estCfoRough(rxFrameRaw, Fs, bpfInfo, []);');

    trueCfo = 12000 * velVal / 1500;
    fprintf('%-5g %-7g %9.2f %9.2f %9.2f %9.2f %9.2f %9.1f\n', ...
        snrVal, velVal, trueCfo, cfoOld, cfoNew, cfoOld - trueCfo, cfoNew - trueCfo, ...
        infoNew.startOffsetSamples);
    fprintf('      方法=%s，调频率=%.1f Hz/s，残差=%.3f，alpha=%.6f，取峰=%.2f Hz\n', ...
        infoNew.method, infoNew.chirpRateHzPerSec, infoNew.fitResidualRad, infoNew.alphaRough, infoNew.cfoFromPeakHz);
end
fprintf('==================================================\n');
