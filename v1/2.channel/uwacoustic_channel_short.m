function [rxChannel, channelInfo] = uwacoustic_channel(tx, Fs, cfgChannel)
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
%   信道处理顺序：TX -> 多普勒时间缩放 -> 多径延迟叠加 -> 可选传播损耗
%   -> 复基带 CFO（可选）-> 高斯白噪声。对于实值带通信号，多普勒时间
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
delaySamples = round(cfg.pathDelays(:) * Fs);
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
rxChannel = zeros(rxLength, 1, 'like', scaled + 1j * scaled);
for pathIndex = 1:numel(pathGains)
    samples = delaySamples(pathIndex) + (1:numel(scaled));
    rxChannel(samples) = rxChannel(samples) + pathGains(pathIndex) * scaled;
end

% 对实值带通信号，多普勒时缩放已带来载波偏移，不再重复叠加 CFO；
% 对复基带信号，cfoHz 可模拟接收端待补偿的残余频偏。
if ~wasReal && cfg.cfoHz ~= 0
    time = (0:rxLength - 1).' / Fs;
    rxChannel = rxChannel .* exp(1j * 2 * pi * cfg.cfoHz * time);
end

% 按实际多径叠加后的平均功率设置噪声，因此 cfg.snrDb 的定义不受路径数
% 和路径增益的影响。复高斯噪声的实、虚部各占一半总噪声功率。
signalPower = mean(abs(rxChannel).^2);
noisePower = signalPower / (10.^(cfg.snrDb / 10));
if wasReal
    % 实带通信号最终保持实值，避免随机路径相位产生不可用的虚部。
    noise = sqrt(noisePower) * randn(rxLength, 1);
else
    noise = sqrt(noisePower / 2) * ...
        (randn(rxLength, 1) + 1j * randn(rxLength, 1));
end
rxChannel = rxChannel + noise;
if wasReal
    rxChannel = real(rxChannel);
end

info = struct();
info.dopplerFactor = dopplerFactor;
info.pathDelaysSeconds = cfg.pathDelays(:);
info.pathDelaysSamples = delaySamples;
info.pathGains = pathGains;
info.pathPhases = phases;
info.spreadingLossDb = spreadingLossDb;
info.absorptionLossDb = absorptionLossDb;
info.signalPower = signalPower;
info.noisePower = noisePower;
info.measuredSnrDb = 10 * log10(signalPower / noisePower);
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
end

function restore_rng(savedRng)
% ONCLEANUP 的回调函数：仅在函数曾固定随机种子时恢复原随机状态。
if ~isempty(savedRng)
    rng(savedRng);
end
end
