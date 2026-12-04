function ldpc = qcLdpcBuildH(matPath)
%QCLDPCBUILDH 从发射端 G_matrix.mat 白盒重建 QC-LDPC 校验矩阵与分层调度表。
%   LD = QCLDPCBUILDH() 或 QCLDPCBUILDH(MATPATH)
%   输入:
%     matPath - G_matrix.mat 路径。缺省先找当前目录 'G_matrix.mat'，
%               找不到再回退 '..\1.transmitter\G_matrix.mat'。
%   输出 LD 字段:
%     .N  .M  .K          - 码长 7744 / 校验位 3872 / 信息位 3872
%     .Z  .mb .kb         - 扩展因子 88 / 行块数 44 / 列块数 44
%     .base               - 44x44 基矩阵 (-1 表示全零块)
%     .PT                 - 稀疏 P_T (3872 x 3872)，与发射端构造完全一致
%     .H                  - 稀疏 H = [P_T | I] (3872 x 7744)
%     .layerCols{44}      - 分层调度表: 每层 3 个信息列块索引
%     .layerShifts{44}    - 分层调度表: 对应循环移位值
%     .numInfoBits        - 3784 (纯数据位)
%     .numCrcBits         - 24   (CRC 位)
%   实现原理:
%     与发射端 generate_QC_LDPC_matrix.m 相同的白盒展开: 基矩阵每个非 -1
%     元素展开为 88x88 循环移位单位阵 circshift(I_z, [0, s])，右接单位阵
%     得到系统形式 H = [P_T | I_M]。分层调度表按行块提取每层的 3 个非零块
%     及其移位值，供 ldpc_decode_layered 逐层译码。
%   本函数不依赖任何工具箱。

if nargin < 1 || isempty(matPath)
    matPath = 'G_matrix.mat';
end
if ~exist(matPath, 'file')
    % MODIFIED: 基于本函数文件位置寻找发射端矩阵，不依赖当前工作目录。
    receiverDir = fileparts(mfilename('fullpath'));
    altPath = fullfile(receiverDir, '..', '1.transmitter', 'G_matrix.mat');
    if exist(altPath, 'file')
        matPath = altPath;
    else
        error('qcLdpcBuildH:MissingMatrix', ...
            '未找到 G_matrix.mat（已尝试当前目录与 ..\1.transmitter）。请先运行发射端 generate_QC_LDPC_matrix。');
    end
end

data = load(matPath, 'P_T_base', 'Z');
if ~isfield(data, 'P_T_base') || ~isfield(data, 'Z')
    error('qcLdpcBuildH:InvalidMatrixFile', 'G_matrix.mat 缺少 P_T_base 或 Z 字段。');
end
P_T_base = data.P_T_base;
Z = data.Z;

[mb, kb] = size(P_T_base);
M = mb * Z;   % 3872 校验位
K = kb * Z;   % 3872 信息位
N = M + K;    % 7744

% ---- 1. 基矩阵展开为稀疏 P_T (与发射端 generate_QC_LDPC_matrix 完全同构) ----
I_z = eye(Z);
PT = sparse(M, K);
for i = 1:mb
    for j = 1:kb
        s = P_T_base(i, j);
        if s ~= -1
            rowIdx = (i-1)*Z + 1 : i*Z;
            colIdx = (j-1)*Z + 1 : j*Z;
            PT(rowIdx, colIdx) = sparse(circshift(I_z, [0, s]));
        end
    end
end

% ---- 2. 系统形式 H = [P_T | I_M] ----
H = [PT, speye(M)];

% ---- 3. 分层调度表: 每行块层内的 3 个非零列块及其移位 ----
layerCols    = cell(mb, 1);
layerShifts  = cell(mb, 1);
for i = 1:mb
    jj = find(P_T_base(i, :) ~= -1);
    if numel(jj) ~= 3
        error('qcLdpcBuildH:UnexpectedBase', ...
            '基矩阵第 %d 行的非零块数不是 3，白盒分层译码器的结构假设不成立。', i);
    end
    layerCols{i}   = jj;
    layerShifts{i} = P_T_base(i, jj);
end

ldpc = struct( ...
    'N', N, 'M', M, 'K', K, 'Z', Z, 'mb', mb, 'kb', kb, ...
    'base', P_T_base, 'PT', PT, 'H', H, ...
    'layerCols', {layerCols}, 'layerShifts', {layerShifts}, ...
    'numInfoBits', 3784, 'numCrcBits', 24);

fprintf('qcLdpcBuildH: 白盒重建 H(%d x %d), 非零元 %d, 分层调度表 %d 层 x 3 块。\n', ...
    M, N, nnz(H), mb);
end
