% WP6 全链路回归：确认新版粗估不改变下游结果
scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '1.transmitter')));
run(fullfile(v1Root, '1.transmitter', 'main.m'));

scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '2.channel')));
addpath(genpath(fullfile(v1Root, '3.receiver')));

testList = [40, 0.0; 30, 3.0; 5, 0.0];
fprintf('\n===== WP6 全链路回归 =====\n');
for t = 1:size(testList, 1)
    snrVal = testList(t, 1);
    velVal = testList(t, 2);
    cfgChannel = default_uwacoustic_config(Fs);
    cfgChannel.profileOverrides = struct('snrDb', snrVal, 'relativeVelocity', velVal, ...
        'pathDelays', 0, 'pathGainsDb', 0, 'pathPhases', 0);
    cfgChannel.randomSeed = 1;
    [rxChannel, ~] = uwacoustic_channel(txFrame, Fs, cfgChannel);

    evalc('run(fullfile(v1Root, ''3.receiver'', ''main.m''));');

    fprintf('  SNR %2d / v %+4.1f : 粗CFO %7.2f Hz，精估 %7.3f Hz，alpha %.8f，CRC %d/%d\n', ...
        snrVal, velVal, cfoHz, cfoFineHz, cfgDoppler.dopplerFactor, ...
        crcInfo.passedBlocks, crcInfo.totalBlocks);
end
