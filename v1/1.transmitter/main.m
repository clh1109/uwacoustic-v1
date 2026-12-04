clc;
% 要传输并在接收端恢复的原始图像。
% MODIFIED: 基于当前脚本位置定位图片，避免从工程根目录运行时找不到文件。
transmitterDir = fileparts(mfilename('fullpath'));
% MODIFIED: 统一入口可注入测试图片；未指定时仍使用 coolLearn.png。
if exist('imagePathOverride','var') && ~isempty(imagePathOverride)
    image_path = imagePathOverride;
else
    image_path = fullfile(transmitterDir, 'coolLearn.png');
end
Fs = 48000;
fc = 12000;

generate_QC_LDPC_matrix;

[infoBit, N_blk, img_size, pad_len] = imageToInfoBit(image_path);
%infoBit = randInfoBit(N_blk)
infoBitWithCrcLdpc = encodeCrcLdpc(infoBit);



interleavedBits = interleaveBlock(infoBitWithCrcLdpc);
% MODIFIED: 每个 LDPC 块前插入固定 QPSK 短导频，支持接收端逐块估计。
% MODIFIED: harsh 最大时延扩展接近百个符号，使用 256 符号训练段。
blockPilotLen = 256;
% MODIFIED: 块保护前缀隔离上一块数据的多径尾巴。
blockGuardLen = 192;
blockPilotSymbols = make_block_pilot(blockPilotLen);
dataSymbols = zeros(3872, N_blk);
for blockIndex = 1:N_blk
    dataSymbols(:, blockIndex) = mapSym(interleavedBits(:, blockIndex).').';
end
symOut = dataSymbols(:).';
framedSymbols = zeros((blockGuardLen + blockPilotLen + 3872) * N_blk, 1);
writeIndex = 1;
for blockIndex = 1:N_blk
    writeIndex = writeIndex + blockGuardLen;
    framedSymbols(writeIndex:writeIndex+blockPilotLen-1) = blockPilotSymbols;
    writeIndex = writeIndex + blockPilotLen;
    framedSymbols(writeIndex:writeIndex+3872-1) = dataSymbols(:, blockIndex);
    writeIndex = writeIndex + 3872;
end
[waveI, waveQ, L, alpha, tap_half] = sym2wav(framedSymbols.');
[dataWave, Fs, fc] = upcarrier(waveI, waveQ, Fs, fc);
txFrame = frameGenerate(dataWave, img_size, N_blk, pad_len, ...
    Fs, fc, L, alpha, tap_half, blockPilotLen, blockGuardLen);

function pilotSymbols = make_block_pilot(pilotLength)
% MODIFIED: 生成确定性 QPSK 块导频，接收端使用同一公式重建。
pilotSymbols = zeros(pilotLength, 1);
pilotBits = mSequenceGen(10);
for pilotIndex = 1:pilotLength
    phaseIndex = mod(2*pilotBits(mod(2*pilotIndex-2,numel(pilotBits))+1) + ...
        pilotBits(mod(2*pilotIndex-1,numel(pilotBits))+1), 4);
    pilotSymbols(pilotIndex) = exp(1j * (pi/4 + phaseIndex*pi/2));
end
end
