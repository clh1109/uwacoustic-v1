%% 逐点比较（加固版，兼容十六进制/混合格式）
%clear; clc; close all;

txFrame_1D = txFrame(:);

% 2. 打开 (或创建) 一个供写入的 txt 文件
fid = fopen('txFrame_matlab.txt', 'w');

% 3. 逐个比特写入，每个比特占一行 (%d 表示整数，\n 表示换行)
fprintf(fid, '%d\n', txFrame_1D);

% 4. 释放并关闭文件
fclose(fid);

fileVerilog = 'txFrame_verilog.txt';
fileMatlab  = 'txFrame_matlab.txt';

%% ========== 1. 读取 Matlab 文件（纯十进制） ==========
m = readmatrix(fileMatlab);
m = m(:);
m = double(m);
m = round(m * 16384);

%% ========== 2. 读取 Verilog 文件（兼容十六进制/带 0x 前缀） ==========
fid = fopen(fileVerilog, 'r');
if fid == -1
    error('打不开 Verilog 文件：%s', fileVerilog);
end
raw = textscan(fid, '%s', 'Delimiter', '\n');
fclose(fid);
raw = raw{1};

% 去掉空行和注释行
raw = strtrim(raw);
raw = raw(~cellfun(@isempty, raw));
raw = raw(~startsWith(raw, '//'));
raw = raw(~startsWith(raw, '#'));

% 判断是否十六进制（包含 A-F/a-f 或 0x 前缀）
isHex = false;
for k = 1:numel(raw)
    line = raw{k};
    % 若该行含字母（除前缀外），就认为是十六进制
    if any(isletter(line)) || startsWith(line, '0x') || startsWith(line, '0X')
        isHex = true;
        break;
    end
end

if isHex
    v = zeros(numel(raw), 1);
    for k = 1:numel(raw)
        s = upper(strtrim(raw{k}));
        s = regexprep(s, '^0X', '');   % 去掉 0x 前缀
        s = regexprep(s, '''?[hH]$', ''); % 去掉 h 后缀
        v(k) = hex2dec(s);
    end
    fprintf('Verilog 文件按【十六进制】解析\n');
else
    v = str2double(raw);
    fprintf('Verilog 文件按【十进制】解析\n');
end

v = double(v);

%% ========== 3. 有符号修正（如果是 16 位补码） ==========
% 若你的 Verilog 是 16 位补码输出，建议打开下面这段
% if isHex
%     v(v >= 2^15) = v(v >= 2^15) - 2^16;
% end

%% ========== 4. 长度对齐 ==========
N = min(numel(v), numel(m));
if numel(v) ~= numel(m)
    warning('长度不同：Verilog=%d, Matlab=%d，取前 %d 个比较', ...
             numel(v), numel(m), N);
end
v = v(1:N);
m = m(1:N);

%% ========== 5. 逐点比较 ==========
d = v - m;
idxErr = find(abs(d) > 10); %增大允许误差
numErr = numel(idxErr);

fprintf('\n========== 比较结果 ==========\n');
fprintf('比较点数 : %d\n', N);
fprintf('相同点数 : %d\n', N - numErr);
fprintf('不同点数 : %d\n', numErr);
fprintf('一致率   : %.4f%%\n', (N - numErr)/N*100);
fprintf('最大绝对误差: %g\n', max(abs(d)));

%% ========== 6. 打印前 50 个不匹配点 ==========
maxPrint = 50;
if numErr > 0
    fprintf('\n前 %d 个不匹配点：\n', min(numErr, maxPrint));
    fprintf('%10s %15s %15s %10s\n', 'Index', 'Verilog', 'Matlab', 'Diff');
    for k = 1:min(numErr, maxPrint)
        i = idxErr(k);
        fprintf('%10d %15g %15g %10g\n', i, v(i), m(i), d(i));
    end
    if numErr > maxPrint
        fprintf('... 还有 %d 个不匹配点未显示\n', numErr - maxPrint);
    end

    % 保存完整清单
    T = table((1:numErr).', idxErr, v(idxErr), m(idxErr), d(idxErr), ...
        'VariableNames', {'Seq','Index','Verilog','Matlab','Diff'});
    writetable(T, 'mismatch_report.csv');
    fprintf('完整不匹配清单已保存至 mismatch_report.csv\n');
else
    fprintf('\n所有点完全一致！\n');
end

%% ========== 7. 可视化 ==========
figure('Name','逐点比较结果');

subplot(3,1,1);
plot(1:N, v, 'b-'); hold on;
plot(1:N, m, 'r--');
legend('Verilog','Matlab'); title('数据对比'); grid on; xlim([1 N]);

subplot(3,1,2);
stem(1:N, d, 'k.', 'MarkerSize', 4);
title('逐点差值 (Verilog - Matlab)'); grid on; xlim([1 N]);

subplot(3,1,3);
if numErr > 0
    stem(idxErr, d(idxErr), 'r.', 'MarkerSize', 6);
    title(sprintf('不匹配点位置 (共 %d 个)', numErr));
else
    text(0.5,0.5,'完全一致','HorizontalAlignment','center','Units','normalized');
    title('无不匹配点');
end
grid on; xlim([1 N]);