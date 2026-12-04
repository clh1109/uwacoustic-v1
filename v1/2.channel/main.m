cfgChannel = default_uwacoustic_config(Fs);
% MODIFIED: 通过一个档位字符串切换环境，避免每次手工改多组参数。
% 可选值：'stable'、'medium'、'harsh'。
if ~exist('channelProfile','var') || isempty(channelProfile)
    channelProfile = 'stable';
end
cfgChannel.environmentProfile = channelProfile;
% 主链路联调采用可复现的单径高信噪比场景，确保长图像帧能完整恢复。
% 需要评估抗多径性能时，可删除以下配置并使用 default_uwacoustic_config 的默认值。
% cfgChannel.pathDelays = 0;
% cfgChannel.pathGainsDb = 0;
% cfgChannel.pathPhases = 0;
% cfgChannel.relativeVelocity = 0;
% cfgChannel.snrDb = 50;
% cfgChannel.distance = 0;
% cfgChannel.arrivalDelay = 0;
% cfgChannel.preListenDuration = 0.1;
% cfgChannel.postListenDuration = 0.1;
% cfgChannel.randomSeed = 1;
% [rxChannel, channelInfo] = uwacoustic_channel(txFrame, Fs, cfgChannel);
cfgChannel.pathDelays = 0;
cfgChannel.pathGainsDb = 0;
cfgChannel.pathPhases = 0;
cfgChannel.relativeVelocity = 0.01;
cfgChannel.snrDb = 40;
cfgChannel.distance = 10;
cfgChannel.arrivalDelay = 0;
cfgChannel.preListenDuration = 0.1;
cfgChannel.postListenDuration = 0.1;
cfgChannel.randomSeed = 1;
[rxChannel, channelInfo] = uwacoustic_channel(txFrame, Fs, cfgChannel);
