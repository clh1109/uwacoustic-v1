function [decodedInfoBits, decodedCrcBits, ldpcInfo] = ldpc_decode(deinterleavedLlr, cfgLdpc)
%LDPC_DECODE 对解交织后的软比特执行自定义 QC-LDPC 译码。

    % 核心修复 3：将外部参数提取移到 persistent 判断外部，防止后续调用报错
    maxIter = 20;
    if nargin >= 2 && isfield(cfgLdpc, 'maxIterations')
        maxIter = cfgLdpc.maxIterations;
    end

    % 1. 持久化存储译码器对象
    persistent decoder H_matrix;
    
    if isempty(decoder)
        % 加载发射端离线生成的 QC-LDPC 基矩阵参数
        if exist('G_matrix.mat', 'file')
            load('G_matrix.mat', 'P_T_base', 'Z');
        else
            error('未找到 G_matrix.mat，请先运行发射端的矩阵生成脚本。');
        end
        
        fprintf('正在接收端重构 %d x %d 稀疏校验矩阵 H...\n', size(P_T_base,1)*Z, size(P_T_base,2)*Z*2);
        
        % --- 2. 利用 P_T_base 在接收端白盒还原稀疏矩阵 P_T ---
        [mb, kb] = size(P_T_base);
        M = mb * Z; % 校验位长度 3872
        K = kb * Z; % 信息位长度 3872
        
        P_T = zeros(M, K);
        I_z = eye(Z);
        for i = 1:mb
            for j = 1:kb
                shift_val = P_T_base(i, j);
                if shift_val ~= -1
                    P_T((i-1)*Z+1:i*Z, (j-1)*Z+1:j*Z) = circshift(I_z, [0, shift_val]);
                end
            end
        end
        
        % --- 3. 构造系统校验矩阵 H = [P_T | I_M] ---
        H_matrix = sparse([P_T, eye(M)]);
        
        % --- 4. 实例化通用 LDPC 译码对象 ---
        decoder = comm.LDPCDecoder(H_matrix, ...
            'MaximumIterationCount', maxIter, ...
            'IterationTerminationCondition', 'Parity check satisfied', ...
            'DecisionMethod', 'Hard decision', ...
            'OutputValue', 'Information part'); 
    end
    
    [E, nBlk] = size(deinterleavedLlr);
    if E ~= 7744
        error('ldpc_decode:InvalidInput','输入 LLR 长度必须为 7744。当前为 %d', E);
    end
    
    numInfo = 3784;
    numCrc = 24;
    
    % 预分配输出空间
    decodedInfoBits = zeros(numInfo, nBlk);
    decodedCrcBits = zeros(numCrc, nBlk);
    
    for b = 1:nBlk
        llr = double(deinterleavedLlr(:, b));
        
        % 限幅防止溢出
        llr = max(min(llr, 32), -32);
        
        % 执行 LDPC 译码
        decoded = step(decoder, llr);
        
        % 提取最终数据流
        decodedInfoBits(:, b) = decoded(1 : numInfo);
        decodedCrcBits(:, b)  = decoded(numInfo+1 : numInfo+numCrc);
    end
    
    ldpcInfo = struct('N', 7744, 'K', 3872, 'numBlocks', nBlk, 'maxIterations', maxIter);
    fprintf('QC-LDPC 译码完成：%d 个数据块。\n', nBlk);
end