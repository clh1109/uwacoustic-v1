% WP6 高速验证：v=±10 m/s（alpha=±0.0067，超出旧网格 0.996~1.004）
scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '1.transmitter')));
run(fullfile(v1Root, '1.transmitter', 'main.m'));

scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '2.channel')));
addpath(genpath(fullfile(v1Root, '3.receiver')));

fprintf('\n===== 高速域验证（旧网格 0.996~1.004 覆盖不到）=====\n');
for velVal = [10.0, -10.0, 12.0]
    cfgChannel = default_uwacoustic_config(Fs);
    cfgChannel.profileOverrides = struct('snrDb', 30, 'relativeVelocity', velVal, ...
        'pathDelays', 0, 'pathGainsDb', 0, 'pathPhases', 0);
    cfgChannel.randomSeed = 1;
    [rxChannel, ~] = uwacoustic_channel(txFrame, Fs, cfgChannel);

    cfgBpf = struct('centerFrequency', 12000, 'signalBandwidth', 8000, ...
        'guardBandwidth', 1000, 'ddcOrder', 128, 'filterOrder', 160, ...
        'compensateGroupDelay', false);
    [rxBpf, bpfInfo] = bpf_bandpass_filter(rxChannel, Fs, cfgBpf);
    evalc('[syncResult, ~, rxFrameRaw] = lfm_sync(rxBpf, Fs, bpfInfo, []);');
    DDCOUT = intermediateF2bb(rxFrameRaw, Fs, cfgBpf);
    evalc('[cfoFine, infoFine] = compCfoSync(DDCOUT, Fs, struct(''fc'', 12000));');

    fprintf('  v=%+5.1f: 真值 %7.2f Hz，精估 %8.3f Hz，alpha %.8f（真值 %.8f），valid=%d\n', ...
        velVal, 12000*velVal/1500, cfoFine, infoFine.dopplerFactor, ...
        1 + velVal/1500, infoFine.valid);
end
