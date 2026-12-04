function [bits, coreInfo] = ldpc_decode_bp(llrIn, ldpc, cfgBp)
%LDPC_DECODE_BP 白盒洪泛式 LDPC 译码器 (min-sum / SPA / NMS / OMS)。
%   [BITS, INFO] = LDPC_DECODE_BP(LLRIN, LD, CFGBP)
%   输入:
%     llrIn - 软信息 LLR 矩阵, 尺寸 N x nBlk (N=7744), 正值表示比特更可能为 0
%     ldpc  - qcLdpcBuildH 输出 (使用 .H)
%     cfgBp - .mode ('minsum'|'spa'|'nms'|'oms', 默认 'nms')
%             .maxIterations (默认 20)
%             .alpha (NMS 归一化系数, 默认 0.75)
%             .beta  (OMS 偏移量, 默认 0.5)
%   输出:
%     bits     - N x nBlk 硬判决 (0/1)
%     coreInfo - .iterUsed (1 x nBlk 每块实际迭代数), .mode
%   算法原理 (洪泛调度置信传播):
%     初始化: 变量节点总后验 L = 信道 LLR, 校验->变量消息 C2V = 0。
%     每轮迭代:
%       1) 变量->校验: V2C = L - C2V (沿每条边);
%       2) 校验节点: SPA: C2V = 2*atanh( prod_{n'~=n} tanh(V2C/2) )
%                    MS : C2V = 符号积 x 最小幅值 (双最小值技巧, 免逐边比较)
%                    NMS: MS 结果乘 alpha;  OMS: 幅值减 beta 后截零;
%       3) 变量节点: L = Lch + 全部入边 C2V 之和;
%       4) 硬判决 b = (L < 0), 检查 H*b' == 0 (mod 2), 全零即提前终止。
%   本实现针对 [P_T|I] 结构 (校验度恒为 4) 全向量化: 3872 校验 x 4 边 x nBlk
%   一次并行完成, 不依赖任何工具箱。

if nargin < 3 || isempty(cfgBp), cfgBp = struct(); end
mode = 'nms';
if isfield(cfgBp, 'mode') && ~isempty(cfgBp.mode), mode = cfgBp.mode; end
maxIter = 20;
if isfield(cfgBp, 'maxIterations') && ~isempty(cfgBp.maxIterations)
    maxIter = cfgBp.maxIterations;
end
alpha = 0.75;
if isfield(cfgBp, 'alpha') && ~isempty(cfgBp.alpha), alpha = cfgBp.alpha; end
beta = 0.5;
if isfield(cfgBp, 'beta') && ~isempty(cfgBp.beta), beta = cfgBp.beta; end

H = ldpc.H;
[M, N] = size(H);
if size(llrIn, 1) ~= N
    error('ldpc_decode_bp:InvalidInput', ...
        '输入 LLR 行数必须等于码长 %d，当前 %d。', N, size(llrIn, 1));
end
nBlk = size(llrIn, 2);
Lch = double(llrIn);

% ---- 边表预计算 (persistent, 按 H 稀疏模式缓存) ----
persistent Hcached edgeVar Wsum;
if isempty(Hcached) || ~isequal(Hcached, H)
    if any(full(sum(H, 2)) ~= 4)
        error('ldpc_decode_bp:UnsupportedDegree', ...
            '白盒实现针对校验度恒为 4 的 [P_T|I] 结构；当前 H 校验度不恒为 4。');
    end
    [iVar, iChk] = find(H.');        %#ok<ASGLU> 转置后按列(即按校验行)分组
    chkVar = reshape(iVar, 4, M).';  % M x 4: 校验 m 连接的 4 个变量索引
    edgeVar = chkVar(:);             % 15488 x 1, 边序 (m-1)*4+k
    % 变量端求和矩阵: Ltot(n,:) += C2V 在 n 的所有入边
    Wsum = sparse(edgeVar, (1:numel(edgeVar))', ones(numel(edgeVar), 1), N, numel(edgeVar));
    Hcached = H;
end

% ---- 消息与状态初始化 ----
C2V = zeros(M, 4, nBlk);            % 校验 -> 变量消息
Ltot = Lch;                         % 变量节点总后验 LLR
iterUsed = zeros(1, nBlk);
doneMask = false(1, nBlk);

for iter = 1:maxIter
    % 1) 变量 -> 校验: V2C = Ltot - C2V (沿每条边)
    V2C = Ltot(edgeVar, :) - reshape(C2V, numel(edgeVar), nBlk);
    V2C = reshape(V2C, M, 4, nBlk);

    % 2) 校验 -> 变量
    switch lower(mode)
        case 'spa'
            T = tanh(V2C / 2);
            T = max(min(T, 1 - 1e-15), -1 + 1e-15);
            % 逐边计算"其余边 tanh 之积"(不采用 prodAll./T, 避免 T=0 时除零)
            ratio = zeros(M, 4, nBlk);
            for k = 1:4
                idx = 1:4;
                idx(k) = [];
                ratio(:, k, :) = prod(T(:, idx, :), 2);
            end
            C2V = 2 * atanh(ratio);
        case {'minsum', 'nms', 'oms'}
            absV = abs(V2C);
            [m1, i1] = min(absV, [], 2);                % M x 1 x nBlk
            i1 = squeeze(i1);                           % M x nBlk
            base = (0:nBlk-1) .* numel(edgeVar) + (0:M-1).' * 4;
            pos = base + i1;                            % 最小值位置的线性索引
            absV2 = absV;
            absV2(pos) = inf;
            m2 = min(absV2, [], 2);                     % 次小值
            sgn = sign(V2C);
            sgn(sgn == 0) = 1;
            sTot = prod(sgn, 2);                        % 符号积
            mag = repmat(m1, 1, 4, 1);
            mag(pos) = m2(:);
            if strcmpi(mode, 'nms')
                mag = mag * alpha;
            elseif strcmpi(mode, 'oms')
                mag = max(mag - beta, 0);
            end
            C2V = sTot .* sgn .* mag;
        otherwise
            error('ldpc_decode_bp:UnknownMode', '未知译码模式: %s', mode);
    end

    % 3) 变量节点更新
    Ltot = Lch + Wsum * reshape(C2V, numel(edgeVar), nBlk);

    % 4) 硬判决 + 奇偶校验提前终止
    bits = double(Ltot < 0);
    syn = mod(H * bits, 2);
    synOk = full(all(syn == 0, 1));
    newlyDone = (~doneMask) & synOk;
    iterUsed(newlyDone) = iter;
    doneMask = doneMask | synOk;
    if all(doneMask), break; end
end
iterUsed(~doneMask) = iter;

coreInfo = struct();
coreInfo.iterUsed = iterUsed;
coreInfo.mode = mode;
fprintf('ldpc_decode_bp [%s]: %d 块译码完成, 平均迭代 %.2f / %d。\n', ...
    mode, nBlk, mean(iterUsed), maxIter);
end
