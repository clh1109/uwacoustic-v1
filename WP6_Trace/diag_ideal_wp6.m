% WP6 诊断三：理想解析场景，隔离「数学」与「真实链路」
% 验证两件事：
%  (1) 对多普勒拉伸后的 LFM 直接解线频，拍频是单频还是扫频？
%  (2) 若先按 1/alpha 预拉伸再解线频，拍频是否回到单频且峰值等于 CFO？
Fs = 48000; fc = 12000; B = 5000; T = 0.1; L = 4800;
tt = (0:L-1).' / Fs;
kChirp = B / T;
lfmTx = cos(2*pi*(fc*tt + 0.5*kChirp*tt.^2));
refPhase = 2*pi*(fc*tt + 0.5*kChirp*tt.^2);
hh = ones(L,1); hh(2:L/2) = 2; hh(L/2+2:L) = 0;
fAxis = (0:L-1).' * Fs / L; fAxis(fAxis > Fs/2) = fAxis(fAxis > Fs/2) - Fs;

for velVal = [0, 3.0]
    alphaTrue = 1 + velVal/1500;
    nY = floor((L-1)/alphaTrue) + 1;
    yDoppler = interp1((0:L-1).', lfmTx, (0:nY-1).'*alphaTrue, 'linear', 0);
    segRaw = [yDoppler; zeros(L-nY, 1)];

    % 情形 A：直接解线频
    anaA = ifft(fft(segRaw) .* hh);
    beatA = anaA .* exp(-1j*refPhase);
    phA = unwrap(angle(beatA));
    fHeadA = (phA(200) - phA(1)) / 199 * Fs / (2*pi);
    fTailA = (phA(end) - phA(end-199)) / 199 * Fs / (2*pi);
    [~, pkA] = max(abs(fft(beatA)));

    % 情形 B：先按 1/alpha 预拉伸回标称长度，再解线频
    segB = interp1((0:nY-1).', yDoppler, (0:L-1).'/alphaTrue, 'linear', 0);
    anaB = ifft(fft(segB) .* hh);
    beatB = anaB .* exp(-1j*refPhase);
    phB = unwrap(angle(beatB));
    fHeadB = (phB(200) - phB(1)) / 199 * Fs / (2*pi);
    fTailB = (phB(end) - phB(end-199)) / 199 * Fs / (2*pi);
    [~, pkB] = max(abs(fft(beatB)));

    fprintf('\n===== 理想场景 v = %+.1f m/s，alpha = %.6f，真值 CFO = %.2f Hz =====\n', ...
        velVal, alphaTrue, fc*(alphaTrue-1));
    fprintf('  A 直接解线频：拍频首 %.1f Hz / 尾 %.1f Hz（扫频量 %.1f Hz），FFT 峰 %.0f Hz\n', ...
        fHeadA, fTailA, fTailA - fHeadA, fAxis(pkA));
    fprintf('  B 预拉伸后解线频：拍频首 %.1f Hz / 尾 %.1f Hz，FFT 峰 %.0f Hz\n', ...
        fHeadB, fTailB, fAxis(pkB));
end
