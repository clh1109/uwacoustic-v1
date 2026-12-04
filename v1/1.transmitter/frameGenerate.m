function txFrame = frameGenerate(dataWave, img_size, N_blk, pad_len, Fs, fc, L, alpha, tap_half, blockPilotLen, blockGuardLen)
% FRAMEGENERATE 水声通信发射帧生成 (含M序列导频)
% 输入：
%   dataWave - 数据调制后的通带波形（列向量），已搬移至载波 fc
%   img_size - 原始图像尺寸 [M, N, P]
%   N_blk    - 数据块数
%   pad_len  - 末尾补0个数
%   Fs       - 系统采样率 (Hz)
%   fc       - 载波频率 (Hz)
%   L        - 过采样倍数
%   alpha    - RRC滚降系数
%   tap_half - RRC单边抽头数
% 输出：
%   txFrame  - 完整发送帧（列向量），帧结构：
%              [保护间隔] [LFM同步头] [保护间隔] [FSK信令头] [保护间隔] [M序列导频] [数据块] [保护间隔]
%

    %% ========== 1. 输入参数预处理 ==========
    if nargin < 10
        blockPilotLen = 256;
        % MODIFIED: 兼容旧调用，同时默认启用 256 符号块导频。
    end
    if nargin < 11
        blockGuardLen = 192;
        % MODIFIED: 与接收端一致的块保护前缀长度。
    end
    dataWave = dataWave(:);

    % 由图像元信息构造 imgInfo（img_size / N_blk / pad_len 由 imageToInfoBit 提供）
    imgInfo.imgSize = img_size;
    imgInfo.nBlk    = N_blk;
    imgInfo.padLen  = pad_len;

    imgSize = imgInfo.imgSize;
    M = imgSize(1); N = imgSize(2);
    P = 1; if length(imgSize) >= 3, P = imgSize(3); end

    if imgInfo.padLen < 0
        error('frameGenerate: padLen 不能为负，请检查输入');
    end

    %% ========== 2. 固定参数定义（与接收端严格一致） ==========
    T_lfm   = 0.1;          % LFM 持续时间 (s)
    B_lfm   = 5000;         % LFM 扫频带宽 (Hz)
    T_guard = 0.02;         % 保护间隔 (s)
    R_fsk   = 100;          % FSK 符号速率 (symbol/s)
    delta_f = 500;          % FSK 两频率间距 (Hz)
    f_fsk0  = fc - delta_f; % 比特 '0' 对应的瞬时频率
    f_fsk1  = fc + delta_f; % 比特 '1' 对应的瞬时频率

    % ====== M序列导频参数（L/alpha/tap_half 来源即 sym2wav 的输出）======
    M_SEQ_ORDER = 10;              % LFSR 阶数 (周期 = 2^10 - 1 = 1023)

    if f_fsk0 <= 0 || f_fsk1 >= Fs/2
        error('frameGenerate: FSK 频率超出有效范围 (0 ~ Fs/2)');
    end

    %% ========== 3. 生成 LFM 同步头 ==========
    t_lfm = (0:1/Fs:T_lfm-1/Fs)';
    k_lfm = B_lfm / T_lfm;
    phase_lfm = 2*pi * (fc * t_lfm + 0.5 * k_lfm * t_lfm.^2);
    lfm = cos(phase_lfm);

    %% ========== 4. 生成保护间隔（全零静音段） ==========
    guardLen = round(T_guard * Fs);
    guard = zeros(guardLen, 1);

    %% ========== 5. 生成 FSK 信令头 ==========
    imgM   = max(1, min(imgInfo.imgSize(1), 2^16-1));
    imgN   = max(1, min(imgInfo.imgSize(2), 2^16-1));
    imgP   = max(1, min(P, 2^8-1));
    padLen = max(0, min(imgInfo.padLen, 2^20-1));
    nBlk   = max(1, min(imgInfo.nBlk, 2^16-1));

    bits = [dec2bits(imgM, 16), ...
            dec2bits(imgN, 16), ...
            dec2bits(imgP, 8),  ...
            dec2bits(padLen, 20), ...
            dec2bits(nBlk, 16), ...
            dec2bits(blockPilotLen, 8), ...
            dec2bits(blockGuardLen, 8), ...
            dec2bits(1, 4)];
    metaBits = bits(:)';

    Ns = round(Fs / R_fsk);
    numBits = length(metaBits);
    totalSamples = numBits * Ns;
    freqSeq = zeros(totalSamples, 1);
    for i = 1:numBits
        idx = (i-1)*Ns + 1 : i*Ns;
        if metaBits(i) == 0
            freqSeq(idx) = f_fsk0;
        else
            freqSeq(idx) = f_fsk1;
        end
    end
    phase = cumsum(2*pi * freqSeq / Fs);
    fskHeader = cos(phase);

    %% ========== 5.5 生成 M 序列导频 ==========
    % M序列 → BPSK → 零插值 → RRC成形 → 上变频
    mSeqBits = mSequenceGen(M_SEQ_ORDER);
    mSeqLen = length(mSeqBits);

    mSeqSym = (2*mSeqBits.' - 1);              % BPSK: 0->-1, 1->+1；行向量

    upsampled = zeros(1, mSeqLen * L);          % 零插值升采样 (L 倍)
    upsampled(1:L:end) = mSeqSym;

    % RRC 滤波器系数
    tap_total = 2 * tap_half + 1;
    t_rrc = (-tap_half : tap_half) / L;
    rrc_coeff = zeros(1, tap_total);
    for n = 1:tap_total
        tau = t_rrc(n);
        if tau == 0
            rrc_coeff(n) = 1 - alpha + 4*alpha/pi;
        elseif abs(tau) == 1/(4*alpha)
            term1 = (1+2/pi)*sin(pi/(4*alpha));
            term2 = (1-2/pi)*cos(pi/(4*alpha));
            rrc_coeff(n) = alpha / sqrt(2) * (term1 + term2);
        else
            pi_t = pi * tau;
            numerator = sin(pi_t*(1-alpha)) + 4*alpha*tau*cos(pi_t*(1+alpha));
            denominator = pi_t * (1 - (4*alpha*tau)^2);
            rrc_coeff(n) = numerator / denominator;
        end
    end
    rrc_coeff = rrc_coeff / max(abs(rrc_coeff));   % 峰值归一化

    mWaveI = conv(upsampled, rrc_coeff);
    mWaveQ = zeros(size(mWaveI));

    len_m = length(mWaveI);
    n_m = 0:len_m-1;                           % 行向量（必须与 mWaveI 同向，否则 .* 隐式扩展成矩阵）
    cos_carrier = cos(2*pi*fc*n_m/Fs);
    sin_carrier = sin(2*pi*fc*n_m/Fs);
    mWave = mWaveI .* cos_carrier - mWaveQ .* sin_carrier;
    mWave = mWave(:);

    %% ========== 6. 拼接完整帧 ==========
    % 帧结构：guard(首) + LFM + guard + FSK + guard + M序列导频 + 数据 + guard(尾)
    frameHeader = [lfm; guard; fskHeader; guard; mWave];
    txFrame = [guard; frameHeader; dataWave; guard];   

    %% ========== 7. 输出帧统计信息 ==========
    fprintf('帧生成完成：\n');
    fprintf('  LFM长度 = %d 点 (%.3f s)\n', length(lfm), T_lfm);
    fprintf('  保护间隔 = %d 点 (%.3f s) ×4（首/尾各1 + 段间2）\n', guardLen, T_guard);
    fprintf('  FSK帧头 = %d 点 (%d bit, %.3f s)\n', length(fskHeader), numBits, numBits/R_fsk);
    fprintf('  M序列导频 = %d 点 (%.3f s)\n', length(mWave), length(mWave)/Fs);
    fprintf('  每块 QPSK 导频 = %d 符号\n', blockPilotLen);
    fprintf('  每块保护前缀 = %d 符号\n', blockGuardLen);
    fprintf('  数据块 = %d 点 (%.3f s)\n', length(dataWave), length(dataWave)/Fs);
    fprintf('  帧总长 = %d 点 (%.3f s)\n', length(txFrame), length(txFrame)/Fs);
end

%% ------------------------------------------------------------------------
function bits = dec2bits(val, nbits)
    bits = zeros(1, nbits);
    for m = 0:nbits-1
        bits(nbits - m) = mod(floor(val / (2^m)), 2);
    end
end
