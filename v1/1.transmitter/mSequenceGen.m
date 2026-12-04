function mSeq = mSequenceGen(order, numBits)
% =========================================================================
% 函数功能：生成 M 序列（最大长度线性反馈移位寄存器序列）
% 算法原理：
%   M序列是LFSR（线性反馈移位寄存器）在本原多项式下产生的周期为 2^n-1 的序列。
%   具有优良的自相关特性，常用于通信系统的同步和信道估计。
% 输入：
%   order   - LFSR 阶数 (例如 10 表示周期为 1023)
%   numBits - 需要的比特长度 (可选，默认返回完整周期)
% 输出：
%   mSeq    - M序列比特向量 (0 和 1)，长度为 numBits 或完整周期
% =========================================================================
    if nargin < 2
        numBits = 2^order - 1;
    end

    switch order
        case 7
            taps = [1, 2];       % 对应 x^7 + x^6 + 1，周期 127
        case 10
            taps = [1, 4];       % 对应 x^10 + x^7 + 1，周期 1023（发射帧导频默认用此）
        case 11
            taps = [1, 3];       % 对应 x^11 + x^9 + 1，周期 2047
        case 15
            taps = [1, 2];       % 对应 x^15 + x^14 + 1，周期 32767
        otherwise
            taps = [1, order-1];
            fprintf('mSequenceGen警告：未预置 %d 阶本原多项式，使用默认 [1, %d]，请自行验证是否最大长度\n', order, order-1);
    end

    % LFSR 实现（全1初始化，避免全0死锁）
    reg = ones(order, 1);
    period = 2^order - 1;
    mSeq = zeros(period, 1);

    for i = 1:period
        mSeq(i) = reg(1);
        feedback = 0;
        for t = 1:length(taps)
            feedback = xor(feedback, reg(taps(t)));
        end
        reg(1:end-1) = reg(2:end);
        reg(end) = feedback;
    end

    % 自检：最大长度 LFSR 跑完恰好 2^n-1 步后，寄存器应【回到全1】
    if ~all(reg == 1)
        warning('mSequenceGen: 阶数 %d 抽头 %s 可能不是本原多项式（未回到全1），请检查 taps！', ...
                order, mat2str(taps));
    end

    % 截取/复制到所需长度
    if numBits > period
        mSeq = repmat(mSeq, ceil(numBits/period), 1);
        mSeq = mSeq(1:numBits);
    elseif numBits < period
        mSeq = mSeq(1:numBits);
    end

    fprintf('✅ M序列生成完成：阶数 %d，周期 %d，输出长度 %d\n', order, period, length(mSeq));
end
