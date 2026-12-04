% =========================================================================
% 函数名称：mapSym
% 功能描述：底层白盒实现格雷编码QPSK映射，不调用Matlab通信工具箱调制函数
% 输入参数：
%    bitIn     : 一维二进制比特数组，取值0/1；总长度必须为偶数
%                对应发射链路：交织模块 coherentInfoBit2interleave 的输出比特流
% 输出参数：
%    symOut    : QPSK归一化复数符号序列，平均功率=1
% 格雷映射规则（2比特一组）：
% [0,0] → +1/√2 + j·1/√2
% [0,1] → -1/√2 + j·1/√2
% [1,1] → -1/√2 - j·1/√2
% [1,0] → +1/√2 - j·1/√2
% 调用位置：发射链路，交织之后、RRC脉冲成形sym2wav之前
% =========================================================================
function symOut = mapSym(bitIn)
    %% 输入合法性校验
    if ~isvector(bitIn)
        error('mapSym ERROR：输入比特流必须为一维向量！');
    end
    bitLength = length(bitIn);
    if mod(bitLength, 2) ~= 0
        error('mapSym ERROR：输入比特总数必须为偶数，当前长度=%d', bitLength);
    end
    if sum((bitIn ~= 0) & (bitIn ~= 1)) > 0
        error('mapSym ERROR：输入仅允许二进制0、1，检测到非法电平！');
    end

    %% 参数初始化
    symbolNum = bitLength / 2;
    symOut = zeros(1, symbolNum);
    normFactor = 1/sqrt(2);    % 功率归一化系数

    %% 逐两比特分组，QPSK格雷映射
    for idx = 1 : symbolNum
        b0 = bitIn(2*idx - 1);
        b1 = bitIn(2*idx);

        if b0 == 0 && b1 == 0
            I = 1; Q = 1;
        elseif b0 == 0 && b1 == 1
            I = -1; Q = 1;
        elseif b0 == 1 && b1 == 1
            I = -1; Q = -1;
        else
            I = 1; Q = -1;
        end
        symOut(idx) = normFactor * (I + 1j * Q);
    end
end