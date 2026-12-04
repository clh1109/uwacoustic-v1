function [recoveredImage, crcInfo] = crc_check_output(decodedInfoBits, decodedCrcBits, imgInfo, cfgOutput)
%CRC_CHECK_OUTPUT 校验每个数据块的 CRC-24A，并重组输出图像。
%   decodedInfoBits 为 LDPC 输出的信息位，decodedCrcBits 为附加 CRC 位。
%   imgInfo.imgSize、imgInfo.padLen 描述图像尺寸及补零长度。
%   cfgOutput.outputImagePath 可指定 PNG 输出路径；为空时只返回图像。
if nargin < 4 || isempty(cfgOutput), cfgOutput = struct(); end
if ~isfield(imgInfo,'imgSize') || ~isfield(imgInfo,'padLen')
    error('crc_check_output:InvalidImageInfo','imgInfo 必须包含 imgSize 和 padLen。');
end
poly = [1;0;0;0;0;1;1;0;0;1;0;0;1;1;0;0;1;1;1;1;1;0;1;1];
nBlk = size(decodedInfoBits,2); pass = false(1,nBlk);
for b = 1:nBlk
    reg = zeros(24,1);
    for k = 1:size(decodedInfoBits,1)
        fb = xor(reg(1),logical(decodedInfoBits(k,b)));
        reg(1:23) = reg(2:24); reg(24) = 0;
        if fb, reg = xor(reg,poly); end
    end
    % MODIFIED: CRC 只依据协议定义的 CRC-24A 余数判定；全零业务块
    % 也是合法数据，不能用“非零”作为额外失败条件。
    pass(b) = isequal(double(reg),double(decodedCrcBits(:,b)));
end
validCount = size(decodedInfoBits,1)*nBlk - imgInfo.padLen;
if validCount < 0 || mod(validCount,8) ~= 0, error('crc_check_output:InvalidLength','图像有效比特长度无效。'); end
bits = decodedInfoBits(:); bits = bits(1:validCount);
pixels = uint8(zeros(validCount/8,1));
for k = 1:numel(pixels), pixels(k) = uint8(sum(double(bits(8*k-7:8*k)).*(2.^(7:-1:0))')); end
sz = imgInfo.imgSize; recoveredImage = reshape(pixels,sz(1),sz(2),sz(3));
if isfield(cfgOutput,'outputImagePath') && ~isempty(cfgOutput.outputImagePath)
    imwrite(recoveredImage,cfgOutput.outputImagePath);
end
crcInfo = struct('crcPass',pass,'passedBlocks',sum(pass),'totalBlocks',nBlk);
fprintf('CRC-24A 校验完成：%d/%d 个数据块通过。\n',sum(pass),nBlk);
end
