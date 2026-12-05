% WP6 诊断四：验证「alpha 搜索 + 拍频尖锐度判优」能否给出正确 CFO
% 判据：尖锐度最大的 alpha 是否等于真值；CFO = fc*(alpha_best-1) 是否命中。
Fs = 48000; fc = 12000; B = 5000; T = 0.1; L = 4800;
tt = (0:L-1).' / Fs;
kChirp = B / T;
lfmTx = cos(2*pi*(fc*tt + 0.5*kChirp*tt.^2));
refPhase = 2*pi*(fc*tt + 0.5*kChirp*tt.^2);
hh = ones(L,1); hh(2:L/2) = 2; hh(L/2+2:L) = 0;
alphaGrid = 0.996:1e-4:1.004;

fprintf('\n===== A. 理想解析场景（含人为帧起点偏移）=====\n');
for velVal = [0, 1.0, 3.0, -3.0]
    alphaTrue = 1 + velVal/1500;
    nY = floor((L-1)/alphaTrue) + 1;
    yDop = interp1((0:L-1).', lfmTx, (0:nY-1).'*alphaTrue, 'linear', 0);
    rxLong = [zeros(400,1); yDop; zeros(200,1)];
    for startOffset = [0, 100, 200]
        segStart = 401 + startOffset;
        seg = rxLong(segStart:segStart+L-1);
        bestSharp = -inf; bestAlpha = 1;
        for q = 1:numel(alphaGrid)
            aCand = alphaGrid(q);
            segA = interp1((1:L).', seg, 1 + (0:L-1).'/aCand, 'linear', 0);
            specA = abs(fft(ifft(fft(segA) .* hh) .* exp(-1j*refPhase)));
            sharpA = max(specA) / (median(specA) + eps);
            if sharpA > bestSharp, bestSharp = sharpA; bestAlpha = aCand; end
        end
        fprintf('  v=%+.1f 偏移%+4d: alpha_best=%.6f (真值 %.6f), CFO=%7.2f Hz (真值 %7.2f), 尖锐度 %.0f\n', ...
            velVal, startOffset, bestAlpha, alphaTrue, fc*(bestAlpha-1), fc*(alphaTrue-1), bestSharp);
    end
end
