% =========================================================
% 精准提取交织器输出中的 24 位 CRC 校验码进行硬核比对
% 映射规律：CRC 位在交织后位于索引 (n*88 + 44) 处
% =========================================================
crc_indices = (0:23) * 88 + 44; 

matlab_crc = matlab_bits(crc_indices);
verilog_crc = verilog_bits(crc_indices);

disp('=========== 24位 CRC 校验码逐位对账单 ===========');
disp(' Bit_Idx | MATLAB | Verilog | 匹配状态');
disp('------------------------------------------------');
for n = 1:24
    match_str = '✅ 吻合';
    if matlab_crc(n) ~= verilog_crc(n)
        match_str = '❌ 翻转';
    end
    fprintf(' CRC[%2d] | %6d | %7d |  %s\n', n-1, matlab_crc(n), verilog_crc(n), match_str);
end
disp('================================================');