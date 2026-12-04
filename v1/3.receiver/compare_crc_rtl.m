function compare_crc_rtl(NB, byteFile, passFile)
%COMPARE_CRC_RTL 对比 Vivado 仿真输出的图像字节流/CRC 结果与 MATLAB 参考。
%   用法: 先运行 transmitter/main.m -> channel/main.m -> receiver/main.m,
%   使工作区存在 decodedInfoBits / decodedCrcBits / imgInfo, 然后把
%   image_bytes.txt / crc_pass.txt 拷到当前目录 (或传入完整路径):
%
%     compare_crc_rtl(527)
%
%   对比内容:
%     1. image_bytes.txt 逐字节 vs crc_check_output 重组图像的像素流
%     2. crc_pass.txt    逐块   vs crcInfo.crcPass
%   判据: 40 dB 链路数据下应逐字节/逐块一致。
%
%   注意: 本脚本运行在 3.receiver 目录下 (自动 cd)。

% ---- 自动切换到脚本所在目录 ----
scriptDir = fileparts(mfilename('fullpath'));
if ~isempty(scriptDir)
    cd(scriptDir);
end

if nargin < 1 || isempty(NB), NB = 527; end
if nargin < 2 || isempty(byteFile)
    byteFile = 'image_bytes.txt';
end
if nargin < 3 || isempty(passFile)
    passFile = 'crc_pass.txt';
end

% ---- 1. 读 RTL 输出 ----
fid = fopen(byteFile, 'rt');
if fid < 0
    error('compare_crc_rtl:OpenFailed', '无法打开 %s', byteFile);
end
rtlBytes = uint8(fscanf(fid, '%x'));
fclose(fid);
nBytes = (3784*NB - 3080) / 8;   % 当前图像的 pad_len = 3080
if numel(rtlBytes) < nBytes
    error('compare_crc_rtl:ShortFile', '字节数不足: 期望 %d, 实际 %d。请确认 NB_BLOCKS 与 NB 一致。', ...
        nBytes, numel(rtlBytes));
end
rtlBytes = rtlBytes(1:nBytes);

fid = fopen(passFile, 'rt');
if fid < 0
    error('compare_crc_rtl:OpenFailed', '无法打开 %s', passFile);
end
raw = fscanf(fid, '%c');
fclose(fid);
rtlPass = raw(raw == '0' | raw == '1') - '0';
if numel(rtlPass) < NB
    error('compare_crc_rtl:ShortPassFile', 'CRC 结果行数不足 (期望 %d, 实际 %d)', NB, numel(rtlPass));
end
rtlPass = rtlPass(1:NB);

% ---- 2. MATLAB 参考 (与 RTL 相同的数学) ----
% 注意: 本文件是函数, 拥有独立工作区, 必须用 evalin('base') 读取
% 命令行工作区里由 receiver/main.m 生成的变量。
try
    decodedInfoBits = evalin('base', 'decodedInfoBits');
    decodedCrcBits  = evalin('base', 'decodedCrcBits');
    imgInfo         = evalin('base', 'imgInfo');
catch
    error('compare_crc_rtl:MissingData', ...
        '命令行工作区缺少 decodedInfoBits/decodedCrcBits/imgInfo, 请先运行 receiver/main.m。');
end
[refImage, crcInfo] = crc_check_output(decodedInfoBits(:, 1:NB), decodedCrcBits(:, 1:NB), imgInfo, []);

refBytes = uint8(refImage(:));
nCmp = numel(refBytes);

% ---- 3. 报告 ----
fprintf('===== RTL vs MATLAB (crc_check_output) 对比 =====\n');
fprintf('块数: %d, 比较字节数: %d\n', NB, nCmp);
byteDiff = nnz(rtlBytes(1:nCmp) ~= refBytes);
fprintf('字节不一致数: %d (%.4f%%)\n', byteDiff, 100*byteDiff/nCmp);
passDiff = nnz(rtlPass(:) ~= crcInfo.crcPass(:));
fprintf('CRC 判定不一致块数: %d / %d\n', passDiff, NB);
fprintf('CRC 通过: RTL 统计与 MATLAB 均应为 %d/%d (MATLAB: %d/%d)\n', ...
    sum(rtlPass), NB, crcInfo.passedBlocks, crcInfo.totalBlocks);

if byteDiff == 0 && passDiff == 0
    fprintf('✅ RTL 图像字节流与 MATLAB 完全一致, CRC 校验逐块一致。\n');
else
    fprintf('⚠️ 存在差异。若个别块 CRC 失败或字节错乱, 请检查激励 hex 与仿真参数。\n');
end
end
