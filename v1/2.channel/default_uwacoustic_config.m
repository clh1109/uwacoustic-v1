function cfgChannel = default_uwacoustic_config(Fs)
%DEFAULT_UWACOUSTIC_CONFIG 创建水声信道的默认配置结构体。
%   CFG = DEFAULT_UWACOUSTIC_CONFIG(FS) 返回与采样率 FS（Hz）对应的
%   配置结构体。调用者通常只需修改其中的路径时延、路径增益、相对速度
%   和信噪比，再传给 UWACOUSTIC_CHANNEL。
%
%   本函数不产生信号，也不执行信道运算。其作用是统一保存水声传播模型
%   的参数，避免在主函数中散落大量魔法数字。系统链路中的典型使用方式：
%       cfg = default_uwacoustic_config(Fs);
%       cfg.snrDb = 10;
%       [rx, info] = uwacoustic_channel(tx, Fs, cfg);
%
%   速度方向约定：relativeVelocity 为正表示收发双方正在靠近，接收信号
%   的时间轴被压缩、频率升高；为负表示双方远离，接收信号的时间轴被拉长。
%   pathGainsDb 是幅度增益（20*log10(幅度)），并非功率增益。

if nargin < 1 || isempty(Fs)
    Fs = 48000;
end

cfgChannel.Fs = Fs;                           % 记录采样率，便于保存配置；主函数仍以输入 Fs 为准
cfgChannel.soundSpeed = 1500;                 % 声速 c，单位 m/s；常用海水近似值约为 1500
cfgChannel.relativeVelocity = 0;              % 径向相对速度 v，单位 m/s；正值靠近、负值远离
cfgChannel.pathDelays = [0, 0.004, 0.011];    % 路径额外时延 tau，单位 s；首个元素通常为直达径 0
cfgChannel.pathGainsDb = [0, -7, -13];        % 路径幅度增益，单位 dB；必须与 pathDelays 一一对应
cfgChannel.pathPhases = [];                   % 路径初相，单位 rad；[] 时随机生成，直达径固定为 0 rad
cfgChannel.enableLargeScaleLoss = false;      % true 时额外施加距离扩散和介质吸收造成的整体损耗
cfgChannel.distance = 1000;                   % 收发器间传播距离 d，单位 m；仅在 enableLargeScaleLoss=true 时生效
cfgChannel.referenceDistance = 1;             % 距离损耗的参考距离 d0，单位 m；通常保留为 1 m
cfgChannel.spreadingExponent = 1.5;           % 几何扩散指数 k；圆柱扩散约 1，球面扩散约 2
cfgChannel.absorptionDbPerKm = 0;             % 介质吸收系数 alpha，单位 dB/km；与载频和海水条件有关
cfgChannel.cfoHz = 0;                         % 残余频偏，单位 Hz；仅对复基带信号生效，用于测试 CFO 补偿
cfgChannel.snrDb = 20;                        % 目标信噪比，单位 dB；相对多径叠加后的总信号功率定义
cfgChannel.randomSeed = [];                   % 随机种子；设为整数可重复随机相位和噪声，[] 则每次不同
cfgChannel.arrivalDelay = [];                 % 首径到达延迟，单位 s；[] 时自动使用 distance/soundSpeed
cfgChannel.preListenDuration = 1;             % 接收机在信号到达前持续监听的时长，单位 s
cfgChannel.postListenDuration = 1;            % 接收机在信号结束后继续监听的时长，单位 s
cfgChannel.receiverListenDuration = [];       % 总监听时长，单位 s；[] 时自动保证完整容纳信号
% MODIFIED: 场景档位入口。可设为 'stable'、'medium' 或 'harsh'；
% uwacoustic_channel 会在保留显式字段优先级的前提下应用对应模板。
cfgChannel.environmentProfile = 'stable';

% MODIFIED: 可选的物理水声扰动开关。默认关闭以保持旧版链路可复现；
% 恶劣环境测试时由调用者打开，不改变 snrDb、路径增益等原有参数含义。
cfgChannel.enableFractionalDelay = true;     % 启用亚采样级路径时延
cfgChannel.enableTimeVaryingFading = false;   % 启用缓慢时变路径幅度
cfgChannel.fadingDepthDb = 3;                 % 每条路径的幅度起伏峰值（dB）
cfgChannel.fadingRateHz = 0.25;               % 路径幅度起伏速率（Hz）
cfgChannel.enableColoredNoise = false;        % 启用低频占优的环境噪声
cfgChannel.coloredNoiseRho = 0.85;            % 一阶有色噪声相关系数
cfgChannel.enableImpulseNoise = false;        % 启用船机/气泡等脉冲噪声
cfgChannel.impulseRateHz = 0.2;               % 脉冲事件平均到达率（Hz）
cfgChannel.impulseDurationSec = 0.01;         % 单次脉冲持续时间（s）
cfgChannel.impulseSnrDb = -3;                 % 脉冲功率相对信号功率（dB）

% ========================================================================
% 信道破坏度模板（默认全部注释）。调试时只取消注释其中“一整套”配置。
% 模板会覆盖上方对应的默认字段；不要同时启用多套模板。
% ========================================================================

% --- 低破坏度：单径、低噪声、无多普勒。适合验证收发链路是否正确。 ---
% cfgChannel.relativeVelocity = 0;
% cfgChannel.pathDelays = 0;
% cfgChannel.pathGainsDb = 0;
% cfgChannel.pathPhases = 0;
% cfgChannel.snrDb = 50;
% cfgChannel.enableLargeScaleLoss = false;
% cfgChannel.distance = 0;
% cfgChannel.randomSeed = 1;

% --- 中破坏度：三径、毫秒级时延、有限噪声和轻微多普勒。 ---
% cfgChannel.relativeVelocity = 0.5;
% cfgChannel.pathDelays = [0, 0.0025, 0.0065];
% cfgChannel.pathGainsDb = [0, -8, -15];
% cfgChannel.pathPhases = [0, 0.8, -1.2];
% cfgChannel.snrDb = 28;
% cfgChannel.enableLargeScaleLoss = false;
% cfgChannel.distance = 500;
% cfgChannel.randomSeed = 2;

% --- 高破坏度：四径、较长时延扩展、较低信噪比和明显多普勒。 ---
% cfgChannel.relativeVelocity = 2.0;
% cfgChannel.pathDelays = [0, 0.004, 0.011, 0.022];
% cfgChannel.pathGainsDb = [0, -5, -11, -18];
% cfgChannel.pathPhases = [0, 1.1, -0.9, 2.4];
% cfgChannel.snrDb = 12;
% cfgChannel.enableLargeScaleLoss = false;
% cfgChannel.distance = 1000;
% cfgChannel.randomSeed = 3;
end
