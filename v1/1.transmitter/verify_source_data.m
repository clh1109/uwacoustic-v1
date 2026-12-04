% =========================================================================
% 脚本名称: verify_source_data.m
% 功能描述: 对比 MATLAB 内存中的 infoBit 与 Verilog 读取的 infoBit_sim.txt
% =========================================================================
disp('正在核对源数据一致性...');

if ~exist('infoBit', 'var')
    error('工作区中找不到 infoBit 变量，请先运行主程序加载数据！');
end

if ~exist('infoBit_sim.txt', 'file')
    error('当前目录下找不到 infoBit_sim.txt 文件！');
end

% 加载并展平数据
verilog_source = load('infoBit_sim.txt');
matlab_source = infoBit(:); % 强制按列展平，与 Verilog 读取顺序对齐

len_mat = length(matlab_source);
len_ver = length(verilog_source);
min_len = min(len_mat, len_ver);

fprintf('MATLAB 源比特数: %d\n', len_mat);
fprintf('Verilog (txt) 源比特数: %d\n', len_ver);

% 寻找第一个不匹配的索引
err_idx = find(matlab_source(1:min_len) ~= verilog_source(1:min_len), 1);

disp('================ 诊断结果 ================');
if isempty(err_idx)
    if len_mat == len_ver
        fprintf('✅ 完美吻合！两边的信源数据完全一致。\n');
    else
        fprintf('⚠️ 局部吻合！前 %d 个比特一致，但总长度不同。\n', min_len);
    end
else
    fprintf('❌ 发现源数据不一致！\n');
    fprintf('   第一个分歧点出现在 Index: %d\n', err_idx);
    fprintf('   MATLAB 内存中的值是: %d\n', matlab_source(err_idx));
    fprintf('   txt 文件中的值是: %d\n', verilog_source(err_idx));
    
    % 打印前 5 个比特看看开头是不是就错了
    fprintf('\n--- 前 5 个比特对比 ---\n');
    fprintf('MATLAB: %d, %d, %d, %d, %d\n', matlab_source(1:5));
    fprintf('txt文件: %d, %d, %d, %d, %d\n', verilog_source(1:5));
end
disp('==========================================');