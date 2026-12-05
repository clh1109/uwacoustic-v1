% WP6 多径鲁棒性：调频率法在四径场景下是否成立、残差门控能否拦住
scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '1.transmitter')));
run(fullfile(v1Root, '1.transmitter', 'main.m'));

scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '2.channel')));
addpath(genpath(fullfile(v1Root, '3.receiver')));
addpath(scriptDir);

tau4 = [0, 0.004, 0.011, 0.022];
pdb4 = [0, -3, -8, -15];
tau3 = [0, 0.005, 0.012];
pdb3 = [0, -5, -12];

testList = { ...
    '单径 40dB v=+3',   40,  3.0,  0,    0; ...
    '双径 3ms v=+3',    30,  3.0,  [0 0.003], [0 -8]; ...
    '三径 12ms v=+3',   30,  3.0,  tau3, pdb3; ...
    '四径 22ms v=0',    30,  0.0,  tau4, pdb4; ...
    '四径 22ms v=+1.5', 15,  1.5,  tau4, pdb4};

fprintf('\n===== 调频率法多径鲁棒性 =====\n');
fprintf('%-20s %9s %9s %9s %9s %9s\n', '场景', '真值', '新版', '新误差', '残差', '方法');
for t = 1:size(testList, 1)
    nameStr = testList{t, 1};
    snrVal  = testList{t, 2};
    velVal  = testList{t, 3};
    tauVal  = testList{t, 4};
    pdbVal  = testList{t, 5};

    cfgChannel = default_uwacoustic_config(Fs);
    cfgChannel.profileOverrides = struct('snrDb', snrVal, 'relativeVelocity', velVal, ...
        'pathDelays', tauVal, 'pathGainsDb', pdbVal, ...
        'pathPhases', zeros(1, numel(tauVal)));
    cfgChannel.randomSeed = 1;
    [rxChannel, ~] = uwacoustic_channel(txFrame, Fs, cfgChannel);

    cfgBpf = struct('centerFrequency', 12000, 'signalBandwidth', 8000, ...
        'guardBandwidth', 1000, 'ddcOrder', 128, 'filterOrder', 160, ...
        'compensateGroupDelay', false);
    [rxBpf, bpfInfo] = bpf_bandpass_filter(rxChannel, Fs, cfgBpf);
    evalc('[syncResult, ~, rxFrameRaw] = lfm_sync(rxBpf, Fs, bpfInfo, []);');
    evalc('[cfoNew, infoNew] = estCfoRough(rxFrameRaw, Fs, bpfInfo, []);');

    trueCfo = 12000 * velVal / 1500;
    fprintf('%-20s %9.2f %9.2f %9.2f %9.3f %9s\n', nameStr, trueCfo, cfoNew, ...
        cfoNew - trueCfo, infoNew.fitResidualRad, infoNew.method);
end
