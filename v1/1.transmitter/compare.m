% =========================================================================
% 脚本名称: compare_waveforms.m
% 功能描述: 全链路发射波形对账诊断工具 (MATLAB vs Verilog)
% =========================================================================
%clear; clc; close all;

%% 1. 数据加载与预处理
disp('正在加载数据，请稍候...');

% 读取 Verilog 仿真输出 (18-bit 有符号十进制)
verilog_file = 'txFrame_verilog.txt';
if ~exist(verilog_file, 'file')
    error('未找到 %s，请确认文件路径！', verilog_file);
end
txFrame_ver = load(verilog_file);

% 假设 MATLAB 的黄金参考数据已存在工作区中，或者从 .mat 文件加载
% 如果在同一工作区运行，请将你的 MATLAB 波形变量赋给 txFrame_mat
% load('matlab_txFrame.mat', 'txFrame'); % 如果保存了mat文件，请解注此行
if ~exist('txFrame', 'var')
    error('工作区中未找到 MATLAB 波形变量 txFrame，请先运行 MATLAB 主程序！');
end

% MATLAB 波形通常是浮点小数，需要定点化对齐 Verilog 的 Q4.14 格式 (乘 2^14 并取整)
txFrame_mat = round(txFrame(:) * 16384); 
txFrame_ver = txFrame_ver(:); % 确保为列向量

%% 2. 宏观对账统计
len_mat = length(txFrame_mat);
len_ver = length(txFrame_ver);
min_len = min(len_mat, len_ver);

fprintf('================ 宏观账本 =================\n');
fprintf('MATLAB 帧总长: %d 点\n', len_mat);
fprintf('Verilog 帧总长: %d 点\n', len_ver);
fprintf('点数差值 (MAT - VER): %d 点\n', len_mat - len_ver);
fprintf('===========================================\n');

%% 3. 逐点比对与“案发现场”捕获
% 计算公共长度内的绝对误差
err_seq = abs(txFrame_mat(1:min_len) - txFrame_ver(1:min_len));

% 设定容差阈值 (容忍定点化带来的微小量化底噪，通常相差不超过 5)
tolerance = 10; 
mismatch_idx = find(err_seq > tolerance, 1);

if isempty(mismatch_idx)
    fprintf('✅ 诊断结论: 在前 %d 个点内，两路波形完美重合！\n', min_len);
    fprintf('   错误原因实锤为纯粹的“尾部截断”或“状态机死锁导致未输出”。\n');
    mismatch_idx = min_len; % 为了后续画图不出错
else
    fprintf('❌ 诊断结论: 波形内容发生偏移或算错！\n');
    fprintf('   分歧点 (第一现场) 发生在第 %d 个点。\n', mismatch_idx);
end

%% 4. 可视化波形探针
figure('Name', '发射链路波形对账诊断', 'Position', [100, 100, 1200, 800]);

% 子图1：全局波形叠加
subplot(3, 1, 1);
plot(txFrame_mat, 'b', 'DisplayName', 'MATLAB (Q4.14)');
hold on;
plot(txFrame_ver, 'r--', 'DisplayName', 'Verilog (18-bit)');
title(sprintf('全局波形比对 (MAT: %d 点, VER: %d 点)', len_mat, len_ver));
legend('Location', 'best');
grid on;

% 子图2：误差分布图
subplot(3, 1, 2);
plot(err_seq, 'k');
title('|MATLAB - Verilog| 绝对误差序列');
ylabel('Error Amplitude');
grid on;

% 子图3：案发现场局部显微镜 (放大断点前后 200 点)
subplot(3, 1, 3);
zoom_start = max(1, mismatch_idx - 200);
zoom_end   = min(min_len, mismatch_idx + 200);

plot(zoom_start:zoom_end, txFrame_mat(zoom_start:zoom_end), 'b.-', 'MarkerSize', 10, 'DisplayName', 'MATLAB');
hold on;
plot(zoom_start:zoom_end, txFrame_ver(zoom_start:zoom_end), 'ro-', 'MarkerSize', 6, 'DisplayName', 'Verilog');
% 标出分歧红线
xline(mismatch_idx, 'r-', 'LineWidth', 2, 'Label', '分歧点');
title(sprintf('案发现场显微镜 (Index: %d ~ %d)', zoom_start, zoom_end));
xlabel('Sample Index');
legend('Location', 'best');
grid on;