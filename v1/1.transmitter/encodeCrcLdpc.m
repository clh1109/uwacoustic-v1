function infoBitWithCrcLdpc = encodeCrcLdpc(infoBit)
    % =========================================================================
    % 函数功能：对输入矩阵进行 CRC-24A 校验和极简白盒 LDPC 编码 (1/2 码率)
    % 输入： infoBit - 尺寸为 [3784, N_blk] 的比特矩阵
    % 输出： infoBitWithCrcLdpc - 尺寸为 [7744, N_blk]
    % =========================================================================
    
    % 1. 利用 persistent 将 G 矩阵驻留在内存中，避免每个数据块重复读取硬盘
    persistent G_mat;
    if isempty(G_mat)
        if exist('G_matrix.mat', 'file')
            data = load('G_matrix.mat', 'G_matrix');
            G_mat = data.G_matrix;
        else
            error('未找到 G_matrix.mat，请先运行 generate_LDPC_matrix.m 脚本。');
        end
    end
    
    [num_bits, num_blocks] = size(infoBit);
    
    if num_bits ~= 3784
        error('输入的比特块长度不等于 3784，请检查输入矩阵。');
    end
    
    % CRC-24A 生成多项式
    poly_lfsr = [1; 0; 0; 0; 0; 1; 1; 0; 0; 1; 0; 0; 1; 1; 0; 0; 1; 1; 1; 1; 1; 0; 1; 1];
    
    K_ldpc = 3872;
    pad_len = K_ldpc - (num_bits + 24); % 计算需要补的 0 的个数 (64个)
    N_out = 7744;
    
    infoBitWithCrcLdpc = zeros(N_out, num_blocks);
    
    for i = 1:num_blocks
        current_block = infoBit(:, i);
        
        % =================================================================
        % A： CRC-24A 编码过程 (LFSR 逻辑)
        % =================================================================
        crc_reg = zeros(24, 1); 
        for k = 1:num_bits
            feedback = xor(crc_reg(1), current_block(k));
            crc_reg(1:23) = crc_reg(2:24);
            crc_reg(24) = 0;
            if feedback
                crc_reg = xor(crc_reg, poly_lfsr);
            end
        end

        % 👇 【新增探针】打印第一个块的前 15 个比特
        if i == 1
            fprintf('\n[MATLAB 探针] 第 1 个块前 15 个比特是:\n');
            for p_idx = 1:15
                fprintf('  -> Bit[%2d] = %d\n', p_idx, current_block(p_idx));
            end
            fprintf('\n[MATLAB 探针] 算出的 24 位纯净余数是: ');
            fprintf('%d', crc_reg);
            fprintf('\n\n');
        end
        % 原有代码
        blockWithCrc = [current_block; crc_reg];

        blockWithCrc = [current_block; crc_reg];
        
        % =================================================================
        % B：补零适配 Filler bits，补齐到 3872 长度
        % =================================================================
        blockPadded = [blockWithCrc; zeros(pad_len, 1)];
        
        % =================================================================
        % C：极简白盒 LDPC 编码 (模 2 矩阵乘法)
        % =================================================================
        encoded_block = zeros(1, N_out);
        
        % 底层运算等效：C = M * G (mod 2)
        % 遍历输入的每一个 bit，如果该 bit 为 1，则与 G 矩阵对应的行进行异或
        for k = 1:K_ldpc
            if blockPadded(k) == 1
                encoded_block = xor(encoded_block, G_mat(k, :));
            end
        end
        
        % 存入输出矩阵 (转置为列向量)
        infoBitWithCrcLdpc(:, i) = encoded_block';
    end
    
    fprintf('输入图像业务数据: %d bits\n', num_bits);
    fprintf('附加 CRC-24A 后: %d bits\n', num_bits + 24);
    fprintf('自动补充 Filler 0 : %d bits\n', pad_len);
    fprintf('白盒 LDPC 实际输入 (K): %d bits\n', K_ldpc);
    fprintf('白盒 LDPC 实际输出 (N): %d bits\n', N_out);
end