% =========================================================================
% 脚本名称: check_bits.m
% 功能描述: 基带 0/1 比特流像素级对账
% =========================================================================

disp('正在加载 Verilog 导出的比特流...');
verilog_bits = load('bits_verilog.txt');

% 将 MATLAB 工作区里矩阵形式的 interleavedBits 按列展平为一维长向量
matlab_bits = interleavedBits(:);

% 确保长度匹配
min_len = min(length(verilog_bits), length(matlab_bits));
fprintf('MATLAB 比特总数: %d\n', length(matlab_bits));
fprintf('Verilog 比特总数: %d\n', length(verilog_bits));

% 寻找第一个不一致的索引位置
err_idx = find(verilog_bits(1:min_len) ~= matlab_bits(1:min_len), 1);

disp('======================================================');
if isempty(err_idx)
    fprintf('✅ 诊断结论：前 %d 个比特完美一致！CRC和LDPC完全正确！\n', min_len);
else
    fprintf('❌ 诊断结论：发现比特错位翻转！\n');
    fprintf('   【第一案发现场】 发生在第 %d 个比特（Index: %d）。\n', err_idx, err_idx);
    fprintf('   MATLAB 算出的值是: %d\n', matlab_bits(err_idx));
    fprintf('   Verilog 算出的值是: %d\n', verilog_bits(err_idx));
    
    % 顺便把案发地前后的几位打印出来看看规律
    disp('--- 案发现场前后 5 个比特对比 ---');
    disp('   Index | MATLAB | Verilog');
    start_idx = max(1, err_idx - 2);
    end_idx   = min(min_len, err_idx + 2);
    for k = start_idx : end_idx
        marker = '  ';
        if k == err_idx, marker = '->'; end
        fprintf('%s %6d | %6d | %7d\n', marker, k, matlab_bits(k), verilog_bits(k));
    end
end
disp('======================================================');