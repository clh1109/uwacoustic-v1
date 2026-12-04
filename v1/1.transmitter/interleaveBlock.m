function interleavedBits = interleaveBlock(infoBitWithCrcLdpc)
    % =========================================================================
    % 函数功能：块交织器（Block Interleaver）
    %          将输入的编码后比特块按行列交织，打散水声信道突发错误
    % 输入：
    %   infoBitWithCrcLdpc - 经过 CRC+LDPC 编码后的比特矩阵
    %                        尺寸为 [7744, N_blk]，每列为一个数据块
    % 输出：
    %   interleavedBits    - 交织后的输出矩阵，尺寸与输入相同 [7744, N_blk]
    % 使用方法：
    %   interleavedBits = interleaveBlock(infoBitWithCrcLdpc);
    % =========================================================================
    % 算法原理：
    % 采用经典矩阵块交织方案：
    %   1. 将每块 7744 bits 按行写入 88×88 的矩阵（88行×88列 = 7744）
    %   2. 按列读出，完成交织
    % 作用：水声信道容易产生连续突发错误，交织后连续错误会被分散
    %      到不同位置，配合 LDPC 纠错能力可以有效恢复数据。
    % 接收端解交织：按列写入、按行读出即可还原原始顺序。

    % 1. 获取输入矩阵维度
    [num_bits, num_blocks] = size(infoBitWithCrcLdpc);

    % 2. 校验输入长度是否匹配 88×88 = 7744
    if num_bits ~= 7744
        error('输入比特块长度应为 7744（88×88 块交织），请检查输入。');
    end

    % 3. 定义交织矩阵行列数
    ROWS = 88;  % 行数
    COLS = 88;  % 列数

    % 4. 预分配输出空间
    interleavedBits = zeros(num_bits, num_blocks);

    % 5. 逐块进行交织处理
    for i = 1:num_blocks
        % 取出当前数据块（列向量）
        current_block = infoBitWithCrcLdpc(:, i);

        % --- 块交织核心逻辑 ---
        % Step 1: 按行写入 88×88 矩阵
        % MATLAB reshape默认按列填充，因此先转置实现"按行写入"
        block_matrix = reshape(current_block, COLS, ROWS)';

        % Step 2: 按列读出，展平为列向量即完成交织
        interleaved_block = block_matrix(:);

        % 存入输出矩阵
        interleavedBits(:, i) = interleaved_block;
    end

    % 6. 打印调试信息
    fprintf('块交织完成！\n');
    fprintf('交织矩阵规格: %d 行 × %d 列\n', ROWS, COLS);
    fprintf('每块比特数: %d bits\n', num_bits);
    fprintf('处理数据块数: %d 块\n', num_blocks);
end