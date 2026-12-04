function [basebandComp, infoDop] = dopplerCompensate(baseband, Fs, cfoTotalHz, cfg)
%DOPPLERCOMPENSATE 多普勒补偿——基带域窄带CFO消除
%   接收基带 z(t) = s(t) * exp(j*2*pi*Δf*t)，乘逆相位因子即可消除CFO。
%
%   输入：
%     baseband    - intermediateF2bb 输出的复基带信号 DDCOUT（列向量）
%     Fs          - 采样率 (Hz)，与全链路一致
%     cfoTotalHz  - 总CFO = 粗CFO(cfoHz) + 精CFO(cfoFineHz)，单位 Hz
%     cfg         - 配置结构体，传 [] 使用默认
%
%   输出：
%     basebandComp - 补偿后的基带复信号（长度不变）
%     infoDop      - 辅助信息结构体
%
%   在完整接收链路中的位置：
%     intermediateF2bb → compCfoSync → 本模块 → 数据解调
%
%   调用示例：
%     cfoTotal = cfoHz + cfoFineHz;
%     [basebandComp, infoDop] = dopplerCompensate(DDCOUT, Fs, cfoTotal);

%% 参数校验与默认
if nargin < 3
    error('dopplerCompensate:MissingArgs', ...
        '必须传入 baseband, Fs, cfoTotalHz 三个参数。');
end
if nargin < 4 || isempty(cfg)
    cfg = struct('method', 'phasor');
end
% MODIFIED: 当信道提供宽带多普勒因子时，启用白盒时间轴重采样；
% 未提供时保持旧版等长窄带相位补偿行为。
if ~isfield(cfg, 'dopplerFactor') || isempty(cfg.dopplerFactor)
    cfg.dopplerFactor = 1;
end
if ~isscalar(Fs) || ~isfinite(Fs) || Fs <= 0
    error('dopplerCompensate:InvalidFs', 'Fs 必须为正数标量。');
end
if ~isscalar(cfoTotalHz) || ~isfinite(cfoTotalHz)
    error('dopplerCompensate:InvalidCfo', 'cfoTotalHz 必须为有限标量。');
end

%% 确保列向量
baseband = baseband(:);
N = length(baseband);
if ~isscalar(cfg.dopplerFactor) || ~isfinite(cfg.dopplerFactor) || cfg.dopplerFactor <= 0
    error('dopplerCompensate:InvalidDopplerFactor', 'dopplerFactor 必须为正数。');
end

%% 先去频偏：乘逆相位旋转因子 exp(-j*2*pi*Δf*t)
% MODIFIED: 必须先旋转后重采样。若先重采样，残余频偏会随 alpha 缩放为
% Δf/alpha，再按 Δf 旋转会留下 Δf*(1-1/alpha) 的系统残差；380.76 s
% 帧长下该残差会累计十余个整周。
tOriginal = (0:N-1).' / Fs;
compPhasor = exp(-1j * 2 * pi * cfoTotalHz * tOriginal);
baseband = baseband .* compPhasor;

%% 再做时间轴重采样：信道 y[n]=x(a*n)，按 n/a 取样恢复标称时间轴
if abs(cfg.dopplerFactor - 1) > 1e-8
    % 线性插值完全白盒，不依赖 Signal Processing Toolbox。
    compensatedLength = floor((N - 1) * cfg.dopplerFactor) + 1;
    sourceAxis = (0:N-1).';
    targetAxis = (0:compensatedLength-1).' / cfg.dopplerFactor;
    baseband = interp1(sourceAxis, baseband, targetAxis, 'linear', 0);
    N = length(baseband);
end
basebandComp = baseband;

%% 输出辅助信息
infoDop = struct();
infoDop.cfoTotalHz = cfoTotalHz;
infoDop.compHasor  = compPhasor;
infoDop.method     = 'phasor_only';
if abs(cfg.dopplerFactor - 1) > 1e-8
    infoDop.method = 'phasor_then_time_resample';
end
infoDop.dopplerFactor = cfg.dopplerFactor;
infoDop.signalLen  = N;
infoDop.Fs         = Fs;

%% 调试打印
fprintf('========================================\n');
fprintf('多普勒补偿（先去频偏、后时间重采样）完成\n');
fprintf('  补偿总CFO = %.2f Hz\n', cfoTotalHz);
fprintf('  信号长度：%d 点 (%.3f s)\n', N, N/Fs);
fprintf('  补偿方法：%s\n', infoDop.method);
fprintf('========================================\n');

end
