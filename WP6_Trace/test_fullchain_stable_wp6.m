% WP6 全链路回归：stable 场景（SNR 40 dB，v=0，单径）确认 CRC 不退化
scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '1.transmitter')));
run(fullfile(v1Root, '1.transmitter', 'main.m'));

scriptDir = fileparts(mfilename('fullpath'));
v1Root = fullfile(fileparts(scriptDir), 'v1');
addpath(genpath(fullfile(v1Root, '2.channel')));
addpath(genpath(fullfile(v1Root, '3.receiver')));

cfgChannel = default_uwacoustic_config(Fs);
cfgChannel.profileOverrides = struct('snrDb', 40, 'relativeVelocity', 0, ...
    'pathDelays', 0, 'pathGainsDb', 0, 'pathPhases', 0);
cfgChannel.randomSeed = 1;
[rxChannel, ~] = uwacoustic_channel(txFrame, Fs, cfgChannel);

evalc('run(fullfile(v1Root, ''3.receiver'', ''main.m''));');

fprintf('\n===== WP6 全链路回归（stable）=====\n');
fprintf('  粗 CFO = %.3f Hz，精估总 CFO = %.3f Hz\n', cfoHz, cfoFineHz);
fprintf('  采用 alpha = %.8f\n', cfgDoppler.dopplerFactor);
fprintf('  CRC 通过 %d/%d\n', crcInfo.passedBlocks, crcInfo.totalBlocks);
fprintf('  图像逐像素一致 = %d\n', isequal(recoveredImage, double(imread(fullfile(v1Root,'coolLearn.png')))));
