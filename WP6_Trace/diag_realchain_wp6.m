% WP6 诊断六：真实链路里拍频的完整形态 + BPF 色散检验
scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '1.transmitter')));
run(fullfile(v1Root, '1.transmitter', 'main.m'));

scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '2.channel')));
addpath(genpath(fullfile(v1Root, '3.receiver')));

fc = 12000; B = 5000; T = 0.1; L = 4800; kChirp = B/T;
tt = (0:L-1).' / Fs;
refPhase = 2*pi*(fc*tt + 0.5*kChirp*tt.^2);
lfmRef = cos(refPhase);
hh = ones(L,1); hh(2:L/2) = 2; hh(L/2+2:L) = 0;

cfgBpf = struct('centerFrequency', 12000, 'signalBandwidth', 8000, ...
    'guardBandwidth', 1000, 'ddcOrder', 128, 'filterOrder', 160, ...
    'compensateGroupDelay', false);

% ---- 第一部分：BPF 是否改变 LFM 的调频率（无多普勒）----
[rxBpf0, bpfInfo0] = bpf_bandpass_filter(txFrame, Fs, cfgBpf);
evalc('[syncResult0, infoLfm0, rxFrameRaw0] = lfm_sync(rxBpf0, Fs, bpfInfo0, []);');
lfmStart0 = syncResult0.frameStartIdx;
segBpf = rxFrameRaw0(1:L);
phB = unwrap(angle(ifft(fft(segBpf) .* hh)));
fitIdx = (400:L-400).';
polyB = polyfit(fitIdx, phB(fitIdx), 2);
fB0 = (polyB(2) + 2*polyB(1)*1) * Fs/(2*pi);
fB1 = (polyB(2) + 2*polyB(1)*(L-400)) * Fs/(2*pi);
fprintf('\n===== BPF 色散检验（无多普勒）=====\n');
fprintf('  BPF 后 LFM 起点 %d，拍频 %.2f -> %.2f Hz，调频率 %.1f Hz/s（标称 50000）\n', ...
    lfmStart0, fB0, fB1, (fB1-fB0)/((L-800)/Fs));

% ---- 第二部分：真实链路各速度下的拍频形态 ----
for velVal = [0, 1.0, 3.0, -3.0]
    cfgChannel = default_uwacoustic_config(Fs);
    cfgChannel.profileOverrides = struct('snrDb', 40, 'relativeVelocity', velVal, ...
        'pathDelays', 0, 'pathGainsDb', 0, 'pathPhases', 0);
    cfgChannel.randomSeed = 1;
    [rxChannel, ~] = uwacoustic_channel(txFrame, Fs, cfgChannel);
    [rxBpf, bpfInfo] = bpf_bandpass_filter(rxChannel, Fs, cfgBpf);
    evalc('[syncResult, infoLfm, rxFrameRaw] = lfm_sync(rxBpf, Fs, bpfInfo, []);');

    seg = rxFrameRaw(1:L);
    beat = ifft(fft(seg) .* hh) .* exp(-1j*refPhase);
    ph = unwrap(angle(beat));
    poly = polyfit(fitIdx, ph(fitIdx), 2);
    fS = (poly(2) + 2*poly(1)*1) * Fs/(2*pi);
    fE = (poly(2) + 2*poly(1)*(L-400)) * Fs/(2*pi);
    chirpRate = (fE-fS)/((L-800)/Fs);
    alphaTrue = 1 + velVal/1500;
    fprintf('\n  v=%+.1f: 拍频 %.1f -> %.1f Hz（调频率 %.0f），真值 CFO %.1f，等效起点偏移 %.0f 采样\n', ...
        velVal, fS, fE, chirpRate, fc*(alphaTrue-1), (fS - fc*(alphaTrue-1))/(kChirp/Fs));
end
