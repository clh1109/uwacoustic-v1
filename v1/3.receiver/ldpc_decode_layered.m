function [bits, coreInfo] = ldpc_decode_layered(llrIn, ldpc, cfgLd)
%LDPC_DECODE_LAYERED 白盒 QC-LDPC 分层归一化最小和译码器 (硬件映射版)。
%   [BITS, INFO] = LDPC_DECODE_LAYERED(LLRIN, LD, CFGLD)
%   输入:
%     llrIn - LLR 矩阵 N x nBlk (N=7744), 正值表示比特更可能为 0
%     ldpc  - qcLdpcBuildH 输出 (使用分层调度表 layerCols/layerShifts)
%     cfgLd - .maxIterations (默认 20)
%             .alpha (归一化系数, 默认 0.75; alpha=1 即纯 min-sum)
%   输出:
%     bits     - N x nBlk 硬判决 (0/1)
%     coreInfo - .iterUsed (1 x nBlk 每块实际迭代数)
%   算法原理 (分层/行块调度):
%     按 44 个行块层顺序处理; 每层 88 个校验节点并行, 每个校验节点合并 4 条
%     输入 (3 个循环移位的信息块 + 1 个校验位), 采用双最小值 min-sum 并乘
%     归一化系数 alpha; 层内更新立即生效 (分层调度收敛约为洪泛调度 2 倍)。
%     每轮全部层处理完后做硬判决与奇偶校验, 全零即提前终止。
%   硬件映射关系:
%     88 x nBlk 的 LLR 阵列 = 硬件 LLR RAM;
%     circshift(·, ±s)       = 88 路桶形移位器 (移位表即 QC_LDPC_BaseMatrix.txt);
%     44 层 for 循环          = 分层调度状态机;
%     checkNode4 双最小值    = 4 输入 min-sum 校验节点单元。
%   移位方向推导: H 块 = circshift(I_z, [0, s]) 使校验 r 连接比特 c = r+s,
%     故比特序 -> 校验序对齐用 circshift(·, -s), 校验序 -> 比特序用 +s。
%   不依赖任何工具箱。

if nargin < 3 || isempty(cfgLd), cfgLd = struct(); end
maxIter = 20;
if isfield(cfgLd, 'maxIterations') && ~isempty(cfgLd.maxIterations)
    maxIter = cfgLd.maxIterations;
end
alpha = 0.75;
if isfield(cfgLd, 'alpha') && ~isempty(cfgLd.alpha), alpha = cfgLd.alpha; end

N = ldpc.N; K = ldpc.K; Z = ldpc.Z; mb = ldpc.mb; kb = ldpc.kb;
if size(llrIn, 1) ~= N
    error('ldpc_decode_layered:InvalidInput', ...
        '输入 LLR 行数必须等于码长 %d，当前 %d。', N, size(llrIn, 1));
end
nBlk = size(llrIn, 2);
Lch = double(llrIn);

% ---- 1. 按 88x88 块粒度填充总后验 LLR ----
Qinfo = cell(1, kb);
for j = 1:kb
    Qinfo{j} = Lch((j-1)*Z + 1 : j*Z, :);
end
Qpar = cell(1, mb);
for l = 1:mb
    Qpar{l} = Lch(K + (l-1)*Z + 1 : K + l*Z, :);
end

% ---- 2. 校验 -> 变量旧消息 (校验序存储, 初值 0) ----
EoldInfo = cell(mb, 1);
EoldPar  = cell(mb, 1);
for l = 1:mb
    nEdge = numel(ldpc.layerCols{l});
    EoldInfo{l} = cell(1, nEdge);
    for k = 1:nEdge
        EoldInfo{l}{k} = zeros(Z, nBlk);
    end
    EoldPar{l} = zeros(Z, nBlk);
end

iterUsed = zeros(1, nBlk);
doneMask = false(1, nBlk);

for iter = 1:maxIter
    % ---- 3. 逐层处理 (mb = 44 层) ----
    for l = 1:mb
        cols   = ldpc.layerCols{l};
        shifts = ldpc.layerShifts{l};
        A = cell(1, 3);
        for k = 1:3
            % 变量->校验消息 = (总后验 - 旧消息), 并对齐到校验序
            A{k} = circshift(Qinfo{cols(k)}, -shifts(k)) - EoldInfo{l}{k};
        end
        Apar = Qpar{l} - EoldPar{l};   % 校验位列重 1, 出边消息恒为信道 LLR

        [E1, E2, E3, Epar] = checkNode4(A{1}, A{2}, A{3}, Apar, alpha);

        Enew = {E1, E2, E3};
        for k = 1:3
            Qinfo{cols(k)} = Qinfo{cols(k)} ...
                - circshift(EoldInfo{l}{k}, shifts(k)) ...
                + circshift(Enew{k}, shifts(k));
            EoldInfo{l}{k} = Enew{k};
        end
        Qpar{l} = Qpar{l} - EoldPar{l} + Epar;
        EoldPar{l} = Epar;
    end

    % ---- 4. 判决 + 奇偶校验提前终止 (基矩阵块运算, 无需组全帧) ----
    okAll = true(1, nBlk);
    for l = 1:mb
        cols   = ldpc.layerCols{l};
        shifts = ldpc.layerShifts{l};
        S = double(Qpar{l} < 0);
        for k = 1:3
            S = xor(S, circshift(double(Qinfo{cols(k)} < 0), -shifts(k)));
        end
        okAll = okAll & all(S == 0, 1);
    end
    newlyDone = (~doneMask) & okAll;
    iterUsed(newlyDone) = iter;
    doneMask = doneMask | okAll;
    if all(doneMask), break; end
end
iterUsed(~doneMask) = iter;

% ---- 5. 输出硬判决 ----
bits = zeros(N, nBlk);
for j = 1:kb
    bits((j-1)*Z + 1 : j*Z, :) = double(Qinfo{j} < 0);
end
for l = 1:mb
    bits(K + (l-1)*Z + 1 : K + l*Z, :) = double(Qpar{l} < 0);
end

coreInfo = struct();
coreInfo.iterUsed = iterUsed;
fprintf('ldpc_decode_layered: %d 块译码完成, 平均迭代 %.2f / %d (alpha=%.2f)。\n', ...
    nBlk, mean(iterUsed), maxIter, alpha);
end

function [E1, E2, E3, E4] = checkNode4(A1, A2, A3, A4, alpha)
%CHECKNODE4 4 输入归一化最小和校验节点 (Z x nBlk 全并行, 双最小值技巧)。
%   对每个校验节点: 输出幅值 = 除自身外的最小幅值 (自身最小则取次小),
%   输出符号 = 总符号积 x 自身符号, 最后乘归一化系数 alpha。
A = cat(3, A1, A2, A3, A4);           % Z x nBlk x 4
S = size(A1, 1) * size(A1, 2);
P = reshape(A, S, 4);
absP = abs(P);
[m1, i1] = min(absP, [], 2);          % S x 1
pos1 = (i1 - 1) * S + (1:S).';        % 各元素最小值所在边的线性索引
absP2 = absP;
absP2(pos1) = inf;
m2 = min(absP2, [], 2);               % 次小值
sgn = sign(P);
sgn(sgn == 0) = 1;
sTot = prod(sgn, 2);                  % 符号积
mag = m1 .* ones(S, 4);
mag(pos1) = m2;
E = (sTot .* sgn) .* mag .* alpha;    % S x 4 (校验序)
E1 = reshape(E(:, 1), size(A1));
E2 = reshape(E(:, 2), size(A1));
E3 = reshape(E(:, 3), size(A1));
E4 = reshape(E(:, 4), size(A1));
end
