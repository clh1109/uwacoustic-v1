function systemResult = run_system(varargin)
%RUN_SYSTEM 统一运行水声图像通信系统。
%   RESULT = RUN_SYSTEM() 使用 stable 信道运行完整链路。
%   RESULT = RUN_SYSTEM('harsh') 使用 harsh 信道运行完整链路。
%   RESULT = RUN_SYSTEM('channelProfile','medium','snrDb',22,...
%       'relativeVelocity',0.8) 使用指定档位并覆盖信道参数。
%
%   可配置字段：
%     channelProfile      'stable' | 'medium' | 'harsh'
%     snrDb               信噪比（dB）
%     relativeVelocity    径向相对速度（m/s）
%     pathDelays          路径时延（s）
%     pathGainsDb         路径幅度增益（dB）
%     pathPhases          路径初相（rad）
%     randomSeed          随机种子
%     showFigure          是否显示恢复图像，默认 true
%
% 修改位置均使用 % MODIFIED: 标注。该入口不依赖当前 MATLAB 工作目录。

% MODIFIED: 使用显式名称值配置，避免手工修改多个 main.m 文件。
runOptions = struct(...
    'channelProfile', 'stable', ...
    'snrDb', [], ...
    'relativeVelocity', [], ...
    'pathDelays', [], ...
    'pathGainsDb', [], ...
    'pathPhases', [], ...
    'imagePath', 'C:\Users\H.H\Desktop\v1\1.transmitter\coolLearn.png', ...
    'randomSeed', 1, ...
    'showFigure', true);
runOptions = parse_run_options(runOptions, varargin{:});

% MODIFIED: 所有模块路径均相对于本入口文件定位。
projectRoot = fileparts(mfilename('fullpath'));
transmitterDir = fullfile(projectRoot, '1.transmitter');
channelDir = fullfile(projectRoot, '2.channel');
receiverDir = fullfile(projectRoot, '3.receiver');
addpath(genpath(transmitterDir));
addpath(genpath(channelDir));
addpath(genpath(receiverDir));

previousDir = pwd;
cleanupDir = onCleanup(@() cd(previousDir)); %#ok<NASGU>
cd(projectRoot);

% MODIFIED: 在隔离工作区执行发射端，避免旧 main.m 的 clear 清除入口配置。
[txFrame, Fs, txSymbols, txFramedSymbols, txInfo] = run_transmitter_script(transmitterDir, runOptions.imagePath);

% MODIFIED: 直接构造信道配置并调用信道函数，避免依赖 channel/main.m
% 中固定的单径调试参数，从而可以由本入口统一控制环境。
channelConfig = default_uwacoustic_config(Fs);
channelConfig.environmentProfile = runOptions.channelProfile;
channelConfig.randomSeed = runOptions.randomSeed;
if ~isempty(runOptions.snrDb), channelConfig.snrDb = runOptions.snrDb; end
if ~isempty(runOptions.relativeVelocity), channelConfig.relativeVelocity = runOptions.relativeVelocity; end
if ~isempty(runOptions.pathDelays), channelConfig.pathDelays = runOptions.pathDelays; end
if ~isempty(runOptions.pathGainsDb), channelConfig.pathGainsDb = runOptions.pathGainsDb; end
if ~isempty(runOptions.pathPhases), channelConfig.pathPhases = runOptions.pathPhases; end

% MODIFIED: 用显式覆盖结构允许用户在 medium/harsh 档位上调整参数。
% 覆盖字段在信道档位模板之后应用，便于单独改变 SNR 或路径。
channelConfig.profileOverrides = struct();
if ~isempty(runOptions.snrDb), channelConfig.profileOverrides.snrDb = runOptions.snrDb; end
if ~isempty(runOptions.relativeVelocity), channelConfig.profileOverrides.relativeVelocity = runOptions.relativeVelocity; end
if ~isempty(runOptions.pathDelays), channelConfig.profileOverrides.pathDelays = runOptions.pathDelays; end
if ~isempty(runOptions.pathGainsDb), channelConfig.profileOverrides.pathGainsDb = runOptions.pathGainsDb; end
if ~isempty(runOptions.pathPhases), channelConfig.profileOverrides.pathPhases = runOptions.pathPhases; end
[rxChannel, channelInfo] = uwacoustic_channel(txFrame, Fs, channelConfig);

% MODIFIED: 接收端也在独立工作区运行，入口只接收最终结果。
receiverResult = run_receiver_script(receiverDir, rxChannel, Fs, runOptions.showFigure, channelInfo);

% MODIFIED: 返回便于脚本、批处理和性能测试使用的统一结果结构体。
systemResult = struct();
systemResult.channelConfig = channelConfig;
systemResult.channelInfo = channelInfo;
systemResult.txFrame = txFrame;
systemResult.rxChannel = rxChannel;
systemResult.txSymbols = txSymbols;
systemResult.txFramedSymbols = txFramedSymbols;
systemResult.txInfo = txInfo;
if isfield(receiverResult, 'recoveredImage'), systemResult.recoveredImage = receiverResult.recoveredImage; end
if isfield(receiverResult, 'crcInfo'), systemResult.crcInfo = receiverResult.crcInfo; end
if isfield(receiverResult, 'imgInfo'), systemResult.imageInfo = receiverResult.imgInfo; end
if isfield(receiverResult, 'dfeInfo'), systemResult.dfeInfo = receiverResult.dfeInfo; end
end

function [txFrame, Fs, txSymbols, txFramedSymbols, txInfo] = run_transmitter_script(transmitterDir, imagePath)
% MODIFIED: 隔离执行发射端脚本，兼容其历史 clc;clear 写法。
imagePathOverride = imagePath;
run(fullfile(transmitterDir, 'main.m'));
txSymbols = symOut(:);
txFramedSymbols = framedSymbols(:);
txInfo = struct('blockPilotLen',blockPilotLen,'blockGuardLen',blockGuardLen,'nBlk',N_blk);
end

function receiverResult = run_receiver_script(receiverDir, rxChannel, Fs, showFigure, channelInfo)
% MODIFIED: 接收端在独立局部工作区运行，避免中间变量污染统一入口。
if ~showFigure
    set(0, 'DefaultFigureVisible', 'off');
end
run(fullfile(receiverDir, 'main.m'));
receiverResult = struct();
if exist('recoveredImage', 'var'), receiverResult.recoveredImage = recoveredImage; end
if exist('crcInfo', 'var'), receiverResult.crcInfo = crcInfo; end
if exist('imgInfo', 'var'), receiverResult.imgInfo = imgInfo; end
if exist('dfeInfo', 'var'), receiverResult.dfeInfo = dfeInfo; end
end

function options = parse_run_options(options, varargin)
% MODIFIED: 白盒解析名称值参数，不使用 eval/evalin。
if isempty(varargin), return; end
if ischar(varargin{1}) || (isstring(varargin{1}) && isscalar(varargin{1}))
    firstValue = lower(char(varargin{1}));
    hasPositionalProfile = ismember(firstValue, {'stable','medium','harsh'});
    if hasPositionalProfile
        options.channelProfile = firstValue;
        varargin = varargin(2:end);
        if isempty(varargin), return; end
    end
    if ~hasPositionalProfile || ~isempty(varargin)
        if mod(numel(varargin), 2) ~= 0
            error('run_system:InvalidArguments', '名称值参数必须成对出现。');
        end
        for index = 1:2:numel(varargin)
            name = lower(char(varargin{index}));
            value = varargin{index+1};
            if strcmp(name, 'channelprofile')
                options.channelProfile = lower(char(value));
            else
                optionNames = fieldnames(options);
                matchIndex = find(strcmpi(optionNames, name), 1);
                if isempty(matchIndex)
                    error('run_system:UnknownOption', '未知配置项：%s', name);
                end
                options.(optionNames{matchIndex}) = value;
            end
        end
        return;
    end
    return;
end
if isstruct(varargin{1}) && numel(varargin) == 1
    supplied = varargin{1};
    names = fieldnames(supplied);
    for index = 1:numel(names)
        name = lower(names{index});
        optionNames = fieldnames(options);
        matchIndex = find(strcmpi(optionNames, name), 1);
        if isempty(matchIndex)
            error('run_system:UnknownOption', '未知配置项：%s', names{index});
        end
        options.(optionNames{matchIndex}) = supplied.(names{index});
    end
    return;
end
error('run_system:InvalidArguments', '请使用档位字符串、结构体或名称值参数。');
end
