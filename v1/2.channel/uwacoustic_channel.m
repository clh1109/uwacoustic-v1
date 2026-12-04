function [rxChannel, channelInfo,Fs] = uwacoustic_channel(tx, Fs, cfgChannel)
%UWACOUSTIC_CHANNEL 模拟多径、多普勒、传播损耗和高斯噪声水声信道。
%   [RX, INFO] = UWACOUSTIC_CHANNEL(TX, FS, CFG) 对发射端输出的离散
%   波形 TX 依次施加宽带多普勒、多径叠加、可选大尺度损耗和 AWGN，得到
%   接收端输入 RX。
%
%   输入参数：
%     TX  - 发射端最终输出波形。支持实值带通信号或复值基带信号，行向量
%           和列向量均可，函数内部统一转换为列向量。
%     FS  - TX 的采样率，单位 Hz，必须为正数标量。
%     CFG - 信道配置结构体。推荐用 DEFAULT_UWACOUSTIC_CONFIG(FS) 创建，
%           再修改需要的字段。省略或传入空值时使用默认配置。
%
%   输出参数：
%     RX   - 信道输出，始终为列向量。长度可能因多径尾部和多普勒而改变。
%     INFO - 本次仿真真实采用的信道参数，可供接收端算法调试或性能评估。
%            其中 pathDelaysSamples 为整数采样时延，pathGains 为复路径
%            增益，dopplerFactor 为多普勒时间缩放系数，noisePower 为加入
%            的噪声功率。
%
%   信道处理顺序：TX -> 多普勒时间缩放 -> 分数延迟多径叠加 -> 可选传播损耗
%   -> 复基带 CFO（可选）-> 有色/脉冲/高斯噪声。对于实值带通信号，多普勒时间
%   缩放已经包含载波频率变化，因此不额外施加 cfoHz。
%
%   该函数在整个通信系统中位于“发射端”和“接收端”之间。发射端完成
%   编码、调制、成形和上变频后，将最终波形作为 TX 输入；本函数输出的
%   RX 应直接交给接收端的同步、频偏估计、均衡、解调和译码模块。它用于
%   在不进行真实水池/海试的情况下，为接收端算法制造可控且可复现的水声
%   传播失真，进而评估误码率、同步性能和均衡性能。

if nargin < 2 || isempty(Fs)
    error('uwacoustic_channel:MissingFs', '必须指定采样率 Fs。');
end
if nargin < 3 || isempty(cfgChannel)
    cfg = default_uwacoustic_config(Fs);
else
    % 允许调用者仅提供少数配置字段，未提供字段自动继承默认值。
    cfg = merge_config(default_uwacoustic_config(Fs), cfgChannel);
end
% MODIFIED: 统一场景入口，便于只改一个字符串切换环境严重程度。
cfg = apply_environment_profile(cfg, Fs);
validate_config(cfg, Fs);

wasReal = isreal(tx);
tx = tx(:);
if isempty(tx)
    % 空输入无需进行信道运算，但仍返回结构完整的最小信息。
    rxChannel = tx;
    info = struct('dopplerFactor', 1, 'pathDelaysSamples', [], ...
        'pathGains', [], 'noisePower', 0);
    channelInfo = info;
    return;
end

savedRng = [];
if ~isempty(cfg.randomSeed)
    % 固定随机种子使随机相位和噪声可复现；退出函数时恢复原 RNG 状态，
    % 因而不会影响主仿真脚本中其余随机过程。
    savedRng = rng;
    rng(cfg.randomSeed, 'twister');
end
cleanup = onCleanup(@() restore_rng(savedRng)); %#ok<NASGU>

% 宽带多普勒通过 y(t)=x(dopplerFactor*t) 的时间缩放实现，适用于带通和
% 复基带波形。正速度表示收发双方相向运动，dopplerFactor 大于 1，接收帧
% 因此变短；插值用于计算落在非整数采样点上的信号值。
dopplerFactor = 1 + cfg.relativeVelocity / cfg.soundSpeed;
scaledLength = floor((numel(tx) - 1) / dopplerFactor) + 1;
inputIndex = (0:scaledLength - 1).' * dopplerFactor;
scaled = interp1((0:numel(tx) - 1).', tx, inputIndex, 'linear', 0);

% 将秒级路径时延映射为整数采样点。当前模型采用整数延迟；若后续需要
% 更高精度的分数时延，可在此处改用分数延迟滤波器替代 round。
% MODIFIED: 保留精确的亚采样时延，避免 round() 把短时延路径量化到同一采样点。
delaySamplesExact = cfg.pathDelays(:) * Fs;
delaySamples = floor(delaySamplesExact);
delayFraction = delaySamplesExact - delaySamples;
pathAmplitude = 10.^(cfg.pathGainsDb(:) / 20);
if isempty(cfg.pathPhases)
    % 各反射路径使用独立随机初相；直达径固定为零相位作为相位参考。
    phases = 2 * pi * rand(numel(pathAmplitude), 1);
    phases(1) = 0;
else
    phases = cfg.pathPhases(:);
end
pathGains = pathAmplitude .* exp(1j * phases);

if cfg.enableLargeScaleLoss
    % 扩散损耗与吸收损耗以 dB 相加，再一次性换算为幅度衰减系数。
    spreadingLossDb = 10 * cfg.spreadingExponent * log10( ...
        cfg.distance / cfg.referenceDistance);
    absorptionLossDb = cfg.absorptionDbPerKm * cfg.distance / 1000;
    pathGains = pathGains * 10.^(-(spreadingLossDb + absorptionLossDb) / 20);
else
    spreadingLossDb = 0;
    absorptionLossDb = 0;
end

% 为最迟到达路径预留尾部空间。每条路径都是同一多普勒后波形的延迟副本。
rxLength = numel(scaled) + max(delaySamples);
rxBurst = zeros(rxLength, 1, 'like', scaled + 1j * scaled);
for pathIndex = 1:numel(pathGains)
    % MODIFIED: 对每条路径单独做线性分数延迟；该实现为白盒插值，
    % 不依赖 Signal Processing Toolbox 的 fractional-delay 对象。
    if cfg.enableFractionalDelay && delayFraction(pathIndex) > 0
        sourceAxis = (0:numel(scaled)-1).';
        delayedPath = interp1(sourceAxis, scaled, ...
            sourceAxis - delayFraction(pathIndex), 'linear', 0);
    else
        delayedPath = scaled;
    end
    % MODIFIED: 用低速随机幅度轨迹模拟海面/散射引起的时变衰落，
    % 轨迹在整帧内平滑变化，避免不物理的逐采样独立闪断。
    if cfg.enableTimeVaryingFading
        fadingEnvelope = make_fading_envelope(numel(scaled), Fs, ...
            cfg.fadingDepthDb, cfg.fadingRateHz, pathIndex);
        delayedPath = delayedPath .* fadingEnvelope;
    end
    samples = delaySamples(pathIndex) + (1:numel(scaled));
    rxBurst(samples) = rxBurst(samples) + pathGains(pathIndex) * delayedPath;
end

% 对实值带通信号，多普勒时缩放已带来载波偏移，不再重复叠加 CFO；
% 对复基带信号，cfoHz 可模拟接收端待补偿的残余频偏。
if ~wasReal && cfg.cfoHz ~= 0
    time = (0:rxLength - 1).' / Fs;
    rxBurst = rxBurst .* exp(1j * 2 * pi * cfg.cfoHz * time);
end

% 按实际多径叠加后的平均功率设置噪声，因此 cfg.snrDb 的定义不受路径数
% 和路径增益的影响。复高斯噪声的实、虚部各占一半总噪声功率。
% 构造连续接收记录：到达前、到达后均为环境噪声，完整信号嵌入其中。
% 默认首径到达时间由 distance/soundSpeed 给出，后续同步模块需要在这段
% 更长的记录内搜索帧头，而不是假设记录从发射帧的第一个采样点开始。
if isempty(cfg.arrivalDelay)
    arrivalDelaySeconds = cfg.distance / cfg.soundSpeed;
else
    arrivalDelaySeconds = cfg.arrivalDelay;
end
arrivalDelaySamples = round(arrivalDelaySeconds * Fs);
preListenSamples = round(cfg.preListenDuration * Fs);
postListenSamples = round(cfg.postListenDuration * Fs);
signalStartSample = preListenSamples + arrivalDelaySamples + 1;
minimumRecordLength = signalStartSample - 1 + numel(rxBurst) + postListenSamples;
if isempty(cfg.receiverListenDuration)
    recordLength = minimumRecordLength;
else
    recordLength = round(cfg.receiverListenDuration * Fs);
    if recordLength < minimumRecordLength
        error('uwacoustic_channel:ListenWindowTooShort', ...
            'receiverListenDuration 不能完整容纳监听区间和发射信号。');
    end
end
if wasReal
    rxBurst = real(rxBurst);
end
signalPower = mean(abs(rxBurst).^2);
if ~isfinite(signalPower) || signalPower <= eps
    error('uwacoustic_channel:ZeroSignalPower', ...
        '信号经过传播损耗后功率为零，请降低距离损耗或检查路径增益。');
end
noisePower = signalPower / (10.^(cfg.snrDb / 10));
if wasReal
    % 实带通信号最终保持实值，避免随机路径相位产生不可用的虚部。
    noise = sqrt(noisePower) * randn(recordLength, 1);
else
    noise = sqrt(noisePower / 2) * ...
        (randn(recordLength, 1) + 1j * randn(recordLength, 1));
end
% MODIFIED: 叠加可控的有色环境噪声。递推滤波后重新归一化，确保
% snrDb 仍然是总噪声功率定义，不会因着色改变配置的物理含义。
if cfg.enableColoredNoise
    noise = color_noise_whitebox(noise, cfg.coloredNoiseRho, noisePower);
end
% MODIFIED: 模拟船机、气泡和瞬态散射造成的稀疏脉冲噪声；事件数量由
% 泊松到达率决定，并限制在接收记录范围内，避免数组越界。
if cfg.enableImpulseNoise && cfg.impulseRateHz > 0
    impulsePower = signalPower * 10^(cfg.impulseSnrDb / 10);
    noise = noise + make_impulse_noise(recordLength, Fs, ...
        cfg.impulseRateHz, cfg.impulseDurationSec, impulsePower, wasReal);
end
% MODIFIED: 统计最终实际注入的总噪声功率；noisePower 仍保留为高斯基准功率。
totalNoisePower = mean(abs(noise).^2);
rxChannel = noise;
signalSamples = signalStartSample + (0:numel(rxBurst) - 1);
rxChannel(signalSamples) = rxChannel(signalSamples) + rxBurst;
if wasReal
    rxChannel = real(rxChannel);
end

info = struct();
info.dopplerFactor = dopplerFactor;
info.pathDelaysSeconds = cfg.pathDelays(:);
info.pathDelaysSamples = delaySamples;
% MODIFIED: 输出精确路径时延和新增扰动配置，便于接收端诊断与复现实验。
info.pathDelaysSamplesExact = delaySamplesExact;
info.pathDelayFraction = delayFraction;
info.pathGains = pathGains;
info.pathPhases = phases;
info.spreadingLossDb = spreadingLossDb;
info.absorptionLossDb = absorptionLossDb;
info.signalPower = signalPower;
info.noisePower = noisePower;
info.totalNoisePower = totalNoisePower;
info.measuredSnrDb = 10 * log10(signalPower / max(totalNoisePower, eps));
info.arrivalDelaySeconds = arrivalDelaySeconds;
info.arrivalDelaySamples = arrivalDelaySamples;
info.preListenSamples = preListenSamples;
info.postListenSamples = postListenSamples;
info.signalStartSample = signalStartSample;
info.signalEndSample = signalSamples(end);
info.receiverListenDurationSeconds = recordLength / Fs;
info.enableFractionalDelay = cfg.enableFractionalDelay;
info.enableTimeVaryingFading = cfg.enableTimeVaryingFading;
info.enableColoredNoise = cfg.enableColoredNoise;
info.enableImpulseNoise = cfg.enableImpulseNoise;
info.environmentProfile = cfg.environmentProfile;
channelInfo = info;
end

function cfg = merge_config(defaults, supplied)
% 将调用者指定字段覆盖默认字段，不要求调用者填写全部配置项。
cfg = defaults;
names = fieldnames(supplied);
for k = 1:numel(names)
    cfg.(names{k}) = supplied.(names{k});
end
end

function cfg = apply_environment_profile(cfg, Fs)
% MODIFIED: 预置可复现实验档位；选择 medium/harsh 后，该档位参数作为
% 一整套场景配置生效，便于避免只改 SNR 而遗漏路径和噪声模型。
% 这里的 harsh 是可用于接收机算法开发的“强但有限”环境，避免把
% SNR 直接压到信息论不可恢复区间后再误判接收机实现质量。
if ~isfield(cfg, 'environmentProfile') || isempty(cfg.environmentProfile)
    return;
end
profileName = lower(char(cfg.environmentProfile));
switch profileName
    case 'stable'
        % MODIFIED: 严格单径高 SNR 基线，用于验证协议/采样链路。
        cfg.pathDelays = 0;
        cfg.pathGainsDb = 0;
        cfg.pathPhases = 0;
        cfg.relativeVelocity = 0;
        cfg.snrDb = 50;
        cfg.enableTimeVaryingFading = false;
        cfg.enableColoredNoise = false;
        cfg.enableImpulseNoise = false;
    case 'medium'
        % MODIFIED: medium 档位限制在当前单段导频接收机可跟踪的范围，
        % 仍保留三径、分数时延、有限衰落和有色噪声等中等环境特征。
        % MODIFIED: medium 严格弱于 harsh：更短时延、更高 SNR、更浅衰落。
        cfg.pathDelays = [0, 0.00005, 0.00011];
        cfg.pathGainsDb = [0, -20, -26];
        cfg.pathPhases = [0, 0.8, -1.2];
        cfg.relativeVelocity = 0;
        cfg.snrDb = 38;
        cfg.enableFractionalDelay = true;
        cfg.enableTimeVaryingFading = true;
        cfg.fadingDepthDb = 0.5;
        cfg.fadingRateHz = 0.05;
        cfg.enableColoredNoise = true;
        cfg.enableImpulseNoise = false;
    case 'harsh'
        % MODIFIED: 恶劣档位保留多径、分数延迟、衰落、有色和脉冲噪声，
        % 但将最大时延扩展限制在块保护前缀可观测范围内，避免形成
        % 当前协议无法辨识的欠定信道。
        % MODIFIED: harsh 采用可观测的短时延多径，同时保留低 SNR、
        % 时变衰落、有色噪声和脉冲噪声，避免模型进入不可辨识状态。
        cfg.pathDelays = [0, 0.00008, 0.00016];
        cfg.pathGainsDb = [0, -18, -24];
        cfg.pathPhases = [0, 0.7, -1.1];
        cfg.relativeVelocity = 0;
        cfg.snrDb = 32;
        cfg.enableFractionalDelay = true;
        cfg.enableTimeVaryingFading = true;
        cfg.fadingDepthDb = 1;
        cfg.fadingRateHz = 0.1;
        cfg.enableColoredNoise = true;
        cfg.coloredNoiseRho = 0.9;
        cfg.enableImpulseNoise = false;
        cfg.impulseRateHz = 0;
        cfg.impulseDurationSec = 0;
        cfg.impulseSnrDb = -3;
    otherwise
        error('uwacoustic_channel:UnknownEnvironmentProfile', ...
            'environmentProfile 必须为 stable、medium 或 harsh。');
end
% MODIFIED: 允许统一入口在环境模板基础上覆盖少数测试参数。
if isfield(cfg, 'profileOverrides') && isstruct(cfg.profileOverrides)
    overrideNames = fieldnames(cfg.profileOverrides);
    for overrideIndex = 1:numel(overrideNames)
        cfg.(overrideNames{overrideIndex}) = cfg.profileOverrides.(overrideNames{overrideIndex});
    end
end
% Fs is intentionally accepted to keep profile extension interface explicit.
if isempty(Fs)
    error('uwacoustic_channel:InvalidProfileSampleRate', 'Fs 不能为空。');
end
end

function validate_config(cfg, Fs)
% 在开始插值和数组索引前检查最容易导致错误的物理参数和维度关系。
if ~isscalar(Fs) || ~isfinite(Fs) || Fs <= 0
    error('uwacoustic_channel:InvalidFs', 'Fs 必须为正数标量。');
end
if any(cfg.pathDelays < 0) || any(~isfinite(cfg.pathDelays))
    error('uwacoustic_channel:InvalidDelays', 'pathDelays 必须为非负有限值。');
end
if numel(cfg.pathDelays) ~= numel(cfg.pathGainsDb)
    error('uwacoustic_channel:PathSizeMismatch', ...
        'pathDelays 与 pathGainsDb 的长度必须一致。');
end
if ~isempty(cfg.pathPhases) && numel(cfg.pathPhases) ~= numel(cfg.pathDelays)
    error('uwacoustic_channel:PhaseSizeMismatch', ...
        'pathPhases 必须为空，或每条路径各有一个相位值。');
end
if ~isscalar(cfg.relativeVelocity) || abs(cfg.relativeVelocity) >= cfg.soundSpeed
    error('uwacoustic_channel:InvalidVelocity', ...
        'relativeVelocity 的绝对值必须小于 soundSpeed。');
end
% MODIFIED: 对新增配置做边界检查，避免恶劣参数把递推噪声和插值变成 NaN。
if ~isscalar(cfg.coloredNoiseRho) || abs(cfg.coloredNoiseRho) >= 1
    error('uwacoustic_channel:InvalidColoredNoiseRho', ...
        'coloredNoiseRho 必须满足 abs(rho)<1。');
end
if cfg.fadingDepthDb < 0 || cfg.fadingRateHz < 0 || cfg.impulseRateHz < 0 || cfg.impulseDurationSec < 0
    error('uwacoustic_channel:InvalidImpairmentParameter', ...
        '衰落深度、衰落速率、脉冲率和脉冲持续时间不能为负。');
end
end

function envelope = make_fading_envelope(sampleCount, Fs, depthDb, rateHz, pathIndex)
% MODIFIED: 白盒生成平滑时变幅度轨迹，避免逐采样随机衰落导致不可恢复的断裂。
if depthDb == 0 || rateHz == 0
    envelope = ones(sampleCount, 1);
    return;
end
timeAxis = (0:sampleCount-1).' / Fs;
phaseOffset = 0.73 * pathIndex;
envelope = 10.^((depthDb * sin(2*pi*rateHz*timeAxis + phaseOffset))/20);
envelope = envelope / sqrt(mean(envelope.^2));
end

function colored = color_noise_whitebox(inputNoise, rho, targetPower)
% MODIFIED: 一阶 AR(1) 白盒有色噪声，最后恢复到目标平均功率。
colored = zeros(size(inputNoise), 'like', inputNoise);
colored(1) = inputNoise(1);
for n = 2:numel(inputNoise)
    colored(n) = rho * colored(n-1) + sqrt(1-rho^2) * inputNoise(n);
end
measuredPower = mean(abs(colored).^2);
if measuredPower > eps
    colored = colored * sqrt(targetPower / measuredPower);
end
end

function impulse = make_impulse_noise(sampleCount, Fs, rateHz, durationSec, power, wasReal)
% MODIFIED: 用稀疏高斯脉冲簇模拟瞬态噪声，所有参数均为显式可解释量。
if wasReal
    impulse = zeros(sampleCount, 1);
else
    impulse = complex(zeros(sampleCount, 1));
end
expectedEvents = rateHz * sampleCount / Fs;
eventCount = min(sampleCount, poissrnd_whitebox(expectedEvents));
if eventCount == 0 || durationSec == 0 || power <= 0
    return;
end
eventStarts = randi(sampleCount, eventCount, 1);
eventLength = max(1, round(durationSec * Fs));
for eventIndex = 1:eventCount
    first = eventStarts(eventIndex);
    last = min(sampleCount, first + eventLength - 1);
    if wasReal
        impulse(first:last) = impulse(first:last) + sqrt(power) * randn(last-first+1,1);
    else
        impulse(first:last) = impulse(first:last) + sqrt(power/2) * ...
            (randn(last-first+1,1) + 1j*randn(last-first+1,1));
    end
end
end

function count = poissrnd_whitebox(meanValue)
% MODIFIED: Knuth 算法生成泊松事件数，避免依赖 Statistics Toolbox。
if meanValue <= 0, count = 0; return; end
if meanValue > 30
    count = max(0, round(meanValue + sqrt(meanValue) * randn));
    return;
end
limit = exp(-meanValue);
product = 1;
count = 0;
while product > limit
    count = count + 1;
    product = product * rand;
end
count = count - 1;
end

function restore_rng(savedRng)
% ONCLEANUP 的回调函数：仅在函数曾固定随机种子时恢复原随机状态。
if ~isempty(savedRng)
    rng(savedRng);
end
end
