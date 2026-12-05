% WP6 诊断：v=+3 时解线频拍频到底长什么样
scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '1.transmitter')));
run(fullfile(v1Root, '1.transmitter', 'main.m'));

scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '2.channel')));
addpath(genpath(fullfile(v1Root, '3.receiver')));

for velVal = [0, 3.0]
    cfgChannel = default_uwacoustic_config(Fs);
    cfgChannel.profileOverrides = struct('snrDb', 40, 'relativeVelocity', velVal, ...
        'pathDelays', 0, 'pathGainsDb', 0, 'pathPhases', 0);
    cfgChannel.randomSeed = 1;
    [rxChannel, chInfo] = uwacoustic_channel(txFrame, Fs, cfgChannel);

    cfgBpf = struct('centerFrequency', 12000, 'signalBandwidth', 8000, ...
        'guardBandwidth', 1000, 'ddcOrder', 128, 'filterOrder', 160, ...
        'compensateGroupDelay', false);
    [rxBpf, bpfInfo] = bpf_bandpass_filter(rxChannel, Fs, cfgBpf);
    evalc('[syncResult, infoLfm, rxFrameRaw] = lfm_sync(rxBpf, Fs, bpfInfo, []);');
    evalc('[cfoOld, infoOld] = estCfoRough(rxFrameRaw, Fs, bpfInfo, []);');

    % 1) rxFrameRaw 前 4800 点的瞬时频率（解析信号相位导数）
    seg = rxFrameRaw(1:4800);
    X = fft(seg); hh = ones(4800,1); hh(2:2400) = 2; hh(2402:4800) = 0;
    ana = ifft(X .* hh);
    instPhase = unwrap(angle(ana));
    instFreq = [0; diff(instPhase)] * Fs / (2*pi);

    % 2) 拍频频谱前 5 峰
    [sortedSpec, sortIdx] = sort(abs(infoOld.beatSpectrum), 'descend');
    fAxis = infoOld.freqAxis;

    fprintf('\n===== v = %+.1f m/s, 信道 dopplerFactor = %.6f =====\n', ...
        velVal, chInfo.dopplerFactor);
    fprintf('  rxFrameRaw 瞬时频率: n=200 -> %.0f Hz, n=2400 -> %.0f Hz, n=4600 -> %.0f Hz\n', ...
        instFreq(200), instFreq(2400), instFreq(4600));
    fprintf('  旧版输出 cfo = %.3f Hz\n', cfoOld);
    fprintf('  拍频频谱前 5 峰:\n');
    for q = 1:5
        fprintf('    %2d) %8.1f Hz  幅度 %.4e\n', q, fAxis(sortIdx(q)), sortedSpec(q));
    end
    % 3) 拍频相位斜率（前 200 点 / 后 200 点）
    beatPhase = unwrap(angle(infoOld.beat));
    slopeHead = (beatPhase(200) - beatPhase(1)) / 199 * Fs / (2*pi);
    slopeTail = (beatPhase(end) - beatPhase(end-199)) / 199 * Fs / (2*pi);
    fprintf('  拍频瞬时频率: 首段 %.1f Hz, 尾段 %.1f Hz\n', slopeHead, slopeTail);
end
