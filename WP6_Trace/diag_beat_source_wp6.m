% WP6 诊断五：拆解拍频失真的三个来源
%  真值     : 解析构造 y(t)=cos(2*pi*(fc*alpha*t + 0.5*k*alpha^2*t^2))
%  信道实现 : interp1(...,'linear') 对带通信号做时间缩放（每周期仅约 3 个采样点）
%  对照     : interp1(...,'spline') 高质量插值
%  偏移     : 解析真值 + 200 采样起点偏移
Fs = 48000; fc = 12000; B = 5000; T = 0.1; L = 4800; kChirp = B/T;
tt = (0:L-1).' / Fs;
refPhase = 2*pi*(fc*tt + 0.5*kChirp*tt.^2);
lfmTx = cos(refPhase);
hh = ones(L,1); hh(2:L/2) = 2; hh(L/2+2:L) = 0;

for velVal = [0, 1.0, 3.0]
    alphaTrue = 1 + velVal/1500;
    nY = floor((L-1)/alphaTrue) + 1;
    srcAxis = (0:L-1).';
    dstAxis = (0:nY-1).' * alphaTrue;
    tScaled = (0:nY-1).' / Fs;
    caseAnalytic = cos(2*pi*(fc*alphaTrue*tScaled + 0.5*kChirp*alphaTrue^2*tScaled.^2));
    caseLinear   = interp1(srcAxis, lfmTx, dstAxis, 'linear', 0);
    caseSpline   = interp1(srcAxis, lfmTx, dstAxis, 'spline');

    fprintf('\n===== v = %+.1f m/s，真值 CFO = %.2f Hz =====\n', velVal, fc*(alphaTrue-1));
    names = {'解析真值', '线性插值(信道)', '样条插值'};
    cases = {caseAnalytic, caseLinear, caseSpline};
    for c = 1:3
        seg = [cases{c}; zeros(L-nY, 1)];
        beat = ifft(fft(seg) .* hh) .* exp(-1j*refPhase);
        ph = unwrap(angle(beat));
        fitIdx = (400:L-400).';
        poly = polyfit(fitIdx, ph(fitIdx), 2);
        fStart = (poly(2) + 2*poly(1)*1) * Fs / (2*pi);
        fEnd   = (poly(2) + 2*poly(1)*(nY-400)) * Fs / (2*pi);
        [~, pk] = max(abs(fft(beat)));
        pkHz = (pk-1)*Fs/L; if pkHz > Fs/2, pkHz = pkHz - Fs; end
        fprintf('  %-14s 拍频 %.1f -> %.1f Hz（调频率 %.0f Hz/s），FFT 峰 %.0f Hz\n', ...
            names{c}, fStart, fEnd, (fEnd-fStart)/((nY-800)/Fs), pkHz);
    end
end

fprintf('\n===== 起点偏移对解析真值的影响（v=+3）=====\n');
alphaTrue = 1 + 3/1500; nY = floor((L-1)/alphaTrue)+1;
tScaled = (0:nY-1).' / Fs;
yTrue = cos(2*pi*(fc*alphaTrue*tScaled + 0.5*kChirp*alphaTrue^2*tScaled.^2));
rxLong = [zeros(400,1); yTrue; zeros(400,1)];
for startOffset = [0, 50, 100, 200]
    seg = rxLong(401+startOffset : 401+startOffset+L-1);
    beat = ifft(fft(seg) .* hh) .* exp(-1j*refPhase);
    ph = unwrap(angle(beat));
    fitIdx = (400:L-400).';
    poly = polyfit(fitIdx, ph(fitIdx), 2);
    fStart = (poly(2) + 2*poly(1)*1) * Fs / (2*pi);
    fprintf('  偏移 %+4d 采样: 拍频起点 %.1f Hz（真值 24.0）\n', startOffset, fStart);
end
