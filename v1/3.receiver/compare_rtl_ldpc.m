function compare_rtl_ldpc(NB, outFile, iterFile)
%COMPARE_RTL_LDPC 对比 Vivado 仿真输出的 LDPC 硬判决与 MATLAB 白盒译码结果。
%   用法 (先运行 transmitter/main.m -> channel/main.m -> receiver/main.m,
%   使工作区存在 deinterleavedLlr; 或者只跑 receiver/main.m 生成它):
%
%     compare_rtl_ldpc(4)
%
%   输出文件默认在当前 MATLAB 目录 (建议把 xsim 运行目录下的
%   ldpc_dec_out.txt / ldpc_dec_iter.txt 拷过来), 或显式传入路径:
%     compare_rtl_ldpc(4, 'D:\xxx\ldpc_dec_out.txt', 'D:\xxx\ldpc_dec_iter.txt')
%
%   对比内容:
%     1. 硬判决比特: RTL 输出 (3872 x NB) 的前 3808 行 vs
%        ldpc_decode_whitebox 的 [decodedInfoBits; decodedCrcBits]
%     2. 每块迭代次数: ldpc_dec_iter.txt vs ldpcInfo.iterationsUsed
%   判据: 40 dB 链路数据下应逐比特一致, 每块迭代次数一致。
%
%   注意: 本脚本运行在 3.receiver 目录下 (自动 cd), 需要白盒译码文件在场。

% ---- 自动切换到脚本所在目录 ----
scriptDir = fileparts(mfilename('fullpath'));
if ~isempty(scriptDir)
    cd(scriptDir);
end

if nargin < 1 || isempty(NB), NB = 4; end
if nargin < 2 || isempty(outFile)
    outFile = 'C:\Users\CNS2026350792\Desktop\receiverRTL\deLDPC\ldpc_dec_out.txt';
end
if nargin < 3 || isempty(iterFile)
    iterFile = 'C:\Users\CNS2026350792\Desktop\receiverRTL\deLDPC\ldpc_dec_iter.txt';
end

% ---- 1. 读 RTL 输出 (每行 1 bit, 共 3872*NB 行) ----
fid = fopen(outFile, 'rt');
if fid < 0
    error('compare_rtl_ldpc:OpenFailed', '无法打开 %s', outFile);
end
raw = fscanf(fid, '%c');
fclose(fid);
bits = raw(raw == '0' | raw == '1') - '0';
nBits = 3872 * NB;
if numel(bits) < nBits
    error('compare_rtl_ldpc:ShortFile', ...
        '输出文件比特数不足: 期望 %d, 实际 %d。请确认 NB_BLOCKS 与 NB 一致。', ...
        nBits, numel(bits));
end
rtlBits = reshape(bits(1:nBits), 3872, NB);

fid = fopen(iterFile, 'rt');
if fid < 0
    error('compare_rtl_ldpc:OpenFailed', '无法打开 %s', iterFile);
end
rtlIters = fscanf(fid, '%d');
fclose(fid);
if numel(rtlIters) < NB
    error('compare_rtl_ldpc:ShortIterFile', '迭代次数文件行数不足 (期望 %d, 实际 %d)', ...
        NB, numel(rtlIters));
end
rtlIters = rtlIters(1:NB).';

% ---- 2. MATLAB 白盒参考 (与 RTL 相同的分层归一化最小和数学) ----
% 注意: 本文件是函数, 拥有独立工作区, 必须用 evalin('base') 读取
% 命令行工作区里由 receiver/main.m 生成的变量。
try
    deinterleavedLlr = evalin('base', 'deinterleavedLlr');
catch
    error('compare_rtl_ldpc:MissingData', ...
        '命令行工作区缺少 deinterleavedLlr, 请先运行 receiver/main.m (或 transmitter+channel+receiver 三个 main)。');
end
[di, dc, li] = ldpc_decode_whitebox(deinterleavedLlr(:, 1:NB), []);

refBits = [di; dc];                     % 3808 x NB
diffMask = rtlBits(1:3808, :) ~= refBits;

% ---- 3. 报告 ----
fprintf('===== RTL vs MATLAB 白盒 (layered-nms) 对比 =====\n');
fprintf('块数: %d, 比较比特数: %d\n', NB, 3808*NB);
fprintf('比特不一致数: %d (%.3f%%)\n', nnz(diffMask), 100*nnz(diffMask)/(3808*NB));
fprintf('迭代次数 RTL    = %s\n', mat2str(rtlIters));
fprintf('迭代次数 MATLAB = %s\n', mat2str(li.iterationsUsed));
fprintf('迭代次数一致: %d\n', isequal(rtlIters, li.iterationsUsed));
for b = 1:NB
    if ~any(diffMask(:, b)) && rtlIters(b) == li.iterationsUsed(b)
        fprintf('  块 %d: ✅ 一致\n', b-1);
    else
        fprintf('  块 %d: ❌ 差异 (比特差 %d, 迭代 %d vs %d)\n', ...
            b-1, nnz(diffMask(:, b)), rtlIters(b), li.iterationsUsed(b));
    end
end

if nnz(diffMask) == 0
    fprintf('✅ RTL 与 MATLAB 白盒逐比特一致, LDPC 译码器 RTL 验证通过。\n');
else
    fprintf('⚠️ 存在比特差异。若差异极少且集中于个别块, 请检查:\n');
    fprintf('   1) 仿真 NB_BLOCKS 是否与本脚本 NB 一致;\n');
    fprintf('   2) 激励 hex 是否为最新链路数据 (llrExtract.m 重新导出);\n');
    fprintf('   3) 定点饱和是否被触发 (低 SNR 场景, 见 ldpc_decode.v 头注释)。\n');
end
end
