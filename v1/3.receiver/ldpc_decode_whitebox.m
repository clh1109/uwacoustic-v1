function [decodedInfoBits, decodedCrcBits, ldpcInfo] = ldpc_decode_whitebox(deinterleavedLlr, cfgLdpc)
%LDPC_DECODE_WHITEBOX 白盒版 LDPC 译码入口 —— ldpc_decode.m 的等价替换。
%   接口与原 ldpc_decode.m 完全一致:
%     [decodedInfoBits, decodedCrcBits, ldpcInfo] = ...
%         ldpc_decode_whitebox(deinterleavedLlr, cfgLdpc)
%   输入:
%     deinterleavedLlr - 解交织后的软信息 LLR, 尺寸 7744 x nBlk (正值 -> 比特 0)
%     cfgLdpc          - 可选配置, 传 [] 使用默认。字段:
%         .algorithm    : 'layered-nms' (默认, 推荐) | 'bp-minsum' | 'bp-nms' | 'bp-spa' | 'bp-oms'
%         .maxIterations: 20
%         .alpha        : 0.75 (NMS 归一化系数)
%         .beta         : 0.5  (OMS 偏移)
%         .matPath      : 'G_matrix.mat' (默认, 自动回退 ..\1.transmitter)
%   输出:
%     decodedInfoBits - 3784 x nBlk 数据位
%     decodedCrcBits  - 24 x nBlk CRC 位
%     ldpcInfo        - 含 .N .K .numBlocks .maxIterations .algorithm .iterationsUsed
%   说明:
%     本函数内部调用纯白盒译码核心 (ldpc_decode_bp / ldpc_decode_layered),
%     不再依赖 comm.LDPCDecoder, 无 Communications Toolbox 要求。
%     若重新生成了 G_matrix.mat, 请执行 clear ldpc_decode_whitebox 清缓存。

if nargin < 2 || isempty(cfgLdpc), cfgLdpc = struct(); end
algorithm = 'layered-nms';
if isfield(cfgLdpc, 'algorithm') && ~isempty(cfgLdpc.algorithm)
    algorithm = cfgLdpc.algorithm;
end
maxIter = 20;
if isfield(cfgLdpc, 'maxIterations') && ~isempty(cfgLdpc.maxIterations)
    maxIter = cfgLdpc.maxIterations;
end
alpha = 0.75;
if isfield(cfgLdpc, 'alpha') && ~isempty(cfgLdpc.alpha), alpha = cfgLdpc.alpha; end
beta = 0.5;
if isfield(cfgLdpc, 'beta') && ~isempty(cfgLdpc.beta), beta = cfgLdpc.beta; end
matPath = 'G_matrix.mat';
if isfield(cfgLdpc, 'matPath') && ~isempty(cfgLdpc.matPath), matPath = cfgLdpc.matPath; end

% ---- 加载并缓存 ldpc 结构 (替代原 comm.LDPCDecoder 对象缓存) ----
persistent ldpcCached matPathCached;
if isempty(ldpcCached) || ~strcmp(matPathCached, matPath)
    ldpcCached = qcLdpcBuildH(matPath);
    matPathCached = matPath;
end
ldpc = ldpcCached;

E = size(deinterleavedLlr, 1);
if E ~= ldpc.N
    error('ldpc_decode_whitebox:InvalidInput', ...
        '输入 LLR 长度必须为 %d。当前为 %d', ldpc.N, E);
end

% 与原 ldpc_decode.m 一致的限幅, 防止译码溢出
llr = max(min(double(deinterleavedLlr), 32), -32);
nBlk = size(llr, 2);

coreCfg = struct('maxIterations', maxIter, 'alpha', alpha, 'beta', beta);
switch lower(algorithm)
    case {'bp-minsum', 'bp-nms', 'bp-spa', 'bp-oms'}
        coreCfg.mode = lower(algorithm(4:end));   % 'minsum' / 'nms' / 'spa' / 'oms'
        [bits, coreInfo] = ldpc_decode_bp(llr, ldpc, coreCfg);
    case 'layered-nms'
        [bits, coreInfo] = ldpc_decode_layered(llr, ldpc, coreCfg);
    otherwise
        error('ldpc_decode_whitebox:UnknownAlgorithm', '未知算法: %s', algorithm);
end

numInfo = ldpc.numInfoBits;
numCrc  = ldpc.numCrcBits;
decodedInfoBits = zeros(numInfo, nBlk);
decodedCrcBits  = zeros(numCrc, nBlk);
for b = 1:nBlk
    decodedInfoBits(:, b) = bits(1:numInfo, b);
    decodedCrcBits(:, b)  = bits(numInfo+1 : numInfo+numCrc, b);
end

ldpcInfo = struct('N', ldpc.N, 'K', ldpc.K, 'numBlocks', nBlk, ...
    'maxIterations', maxIter, 'algorithm', algorithm, ...
    'iterationsUsed', coreInfo.iterUsed);
fprintf('白盒 QC-LDPC 译码完成 [%s]: %d 个数据块, 平均迭代 %.2f。\n', ...
    algorithm, nBlk, mean(coreInfo.iterUsed));
end
