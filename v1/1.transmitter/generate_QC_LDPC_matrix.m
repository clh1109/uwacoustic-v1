% =========================================================================
% 脚本名称：generate_QC_LDPC_matrix.m
% 功能描述：生成具有真实纠错能力、对硬件极度友好的 QC-LDPC 校验/生成矩阵
% 规格：码长 N=7744, 信息位 K=3872, 校验位 M=3872 (码率 1/2)
% =========================================================================

K = 3872;
N = 7744;
M = N - K;

% 1. QC-LDPC 核心参数：扩展因子 Z
% 将 3872 拆分为 44 块，每块大小为 88x88
Z = 88;     
mb = M / Z; % 44 行块
kb = K / Z; % 44 列块

fprintf('开始构造真正的 QC-LDPC 矩阵，扩展因子 Z = %d...\n', Z);

% 2. 构造基矩阵 (Base Matrix)
% 基矩阵记录了每个 88x88 子块的"循环移位值"。 -1 表示全零阵。
P_T_base = -1 * ones(mb, kb);

% 采用代数规律（类似 Array Code）确定移位值，保证纠错性能（列重设为 3）
% 这种确定性的规律保证了每次运行结果绝对一致，且没有长度为 4 的短环
for j = 1:kb
    % 确定当前列的 3 个非零块的行索引
    r1 = mod(j, mb) + 1;
    r2 = mod(j + 13, mb) + 1;
    r3 = mod(j + 27, mb) + 1;
    
    % 赋予确定性的循环移位步长 (0 到 Z-1 之间)
    P_T_base(r1, j) = mod(j * 3, Z);
    P_T_base(r2, j) = mod(j * 7, Z);
    P_T_base(r3, j) = mod(j * 11, Z);
end

% 3. 展开为完整的稀疏矩阵 P_T (3872 x 3872)
P_T = zeros(M, K);
I_z = eye(Z); % 基础单位阵

for i = 1:mb
    for j = 1:kb
        shift_val = P_T_base(i, j);
        if shift_val ~= -1
            % 如果不是 -1，则放入循环右移 shift_val 位的单位矩阵
            row_idx = (i-1)*Z + 1 : i*Z;
            col_idx = (j-1)*Z + 1 : j*Z;
            P_T(row_idx, col_idx) = circshift(I_z, [0, shift_val]);
        end
    end
end

% 4. 组装系统生成矩阵 G = [I_K | P_T']
% 注意：H = [P_T | I_M]，所以 G = [I_K | P_T']，确保 C = M * G
I_K = eye(K);
G_matrix = [I_K, P_T']; % 尺寸为 3872 x 7744

% 5. 保存供 MATLAB 使用的 MAT 文件
save('G_matrix.mat', 'G_matrix', 'P_T_base', 'Z');
fprintf('成功保存 MATLAB 参考矩阵：G_matrix.mat (尺寸: %d x %d)\n', size(G_matrix, 1), size(G_matrix, 2));

% 6. 【硬件接口】导出供 Verilog/SystemC 读取的系数
% 硬件不需要存庞大的 3872x7744 矩阵，只需要存极其轻量的 P_T_base 基矩阵即可
fid = fopen('QC_LDPC_BaseMatrix.txt', 'w');
fprintf(fid, '// QC-LDPC Base Matrix Shifts (Row by Row)\n');
fprintf(fid, '// Z = %d, mb = %d, kb = %d\n', Z, mb, kb);
for i = 1:mb
    fprintf(fid, '%d, ', P_T_base(i, :));
    fprintf(fid, '\n');
end
fclose(fid);
fprintf('成功导出硬件配置文件：QC_LDPC_BaseMatrix.txt (极度节约 BRAM)\n');