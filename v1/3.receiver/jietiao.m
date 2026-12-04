function [deinterleaved_llr ]= jietiao(symEstOut, dfeInfo, imgInfo)
    % =========================================================================
    % QPSK 软解调与块解交织
    % 依赖工作区变量: symEstOut, dfeInfo, imgInfo
    % =========================================================================
    
    %% 1. 提取纯数据段符号
    % 剔除掉均衡器头部的 M 序列导频，仅保留有效数据符号
    lenTrain = dfeInfo.lenTrain;
    dataSyms = symEstOut(lenTrain + 1 : end);
    
    fprintf('开始软解调，提取有效数据符号: %d 个\n', length(dataSyms));
    
    %% 2. QPSK 到 LLR 的软解调 (白盒映射)
    % 根据发射端 mapSym.m 的格雷映射规则：
    % b0=0,b1=0 -> I=1, Q=1
    % b0=0,b1=1 -> I=-1,Q=1
    % b0=1,b1=1 -> I=-1,Q=-1
    % b0=1,b1=0 -> I=1, Q=-1
    % 规律推导：
    % 实部 I 完全由 b1 决定 (I>0 对应 b1=0)
    % 虚部 Q 完全由 b0 决定 (Q>0 对应 b0=0)
    
    % 我们定义 LLR = log(P(bit=0) / P(bit=1))。值越大，越大概率是 0。
    % 因此，直接取符号的实部和虚部作为 LLR 软信息（为了防止后续溢出，可以乘以一个缩放因子或限幅）
    llr_b0 = imag(dataSyms);  % 虚部对应 b0
    llr_b1 = real(dataSyms);  % 实部对应 b1
    
    % 将 b0 和 b1 交替拼接，恢复成一维 LLR 序列
    totalBits = length(dataSyms) * 2;
    llr_stream = zeros(totalBits, 1);
    llr_stream(1:2:end) = llr_b0;
    llr_stream(2:2:end) = llr_b1;
    
    % LLR 限幅，防止输入 LDPC 译码器时数值溢出
    LLR_MAX = 32;
    llr_stream(llr_stream > LLR_MAX) = LLR_MAX;
    llr_stream(llr_stream < -LLR_MAX) = -LLR_MAX;
    
    %% 3. 块解交织 (Block De-interleaving)
    % 发射端是：按行写入 88x88 矩阵，按列读出
    % 接收端应：按列写入 88x88 矩阵，按行读出
    
    % 每块的比特数为 88 * 88 = 7744 (发射端定死的规则)
    ROWS = 88;
    COLS = 88;
    blockSize = ROWS * COLS;
    nBlk = imgInfo.nBlk;
    
    if length(llr_stream) ~= blockSize * nBlk
        error('解调后的比特总数与数据块容量不匹配！');
    end
    
    % 重塑为 [7744, nBlk] 的矩阵，每一列代表一个数据块的 LLR
    llr_matrix = reshape(llr_stream, blockSize, nBlk);
    deinterleaved_llr = zeros(size(llr_matrix));
    
    for i = 1:nBlk
        current_block = llr_matrix(:, i);
        
        % 第一步：按列写入 88x88 矩阵 (MATLAB 默认就是按列填充)
        block_mat = reshape(current_block, ROWS, COLS);
        
        % 第二步：按行读出 (转置后再按列展平)
        deinterleaved_llr(:, i) = reshape(block_mat', blockSize, 1);
    end
    
    fprintf('LLR 软解调与块解交织完成！\n');
    fprintf('准备送入 LDPC 译码器的数据维度: [%d, %d]\n', size(deinterleaved_llr, 1), size(deinterleaved_llr, 2));