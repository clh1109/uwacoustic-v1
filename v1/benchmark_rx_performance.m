% =========================================================================
% 脚本名称: benchmark_rx_performance.m
% 注意记得把脚本中三条路径改成你自己电脑的对应路径
% 功能: 深度诊断版 - YJLM水声通信系统接收端性能边界摸底自动化测试脚本
% 原诊断项: 粗估CFO、精估CFO、FSK解调出的数据块数、训练期MSE、数据期MSE
% 新增(根因定位版 v2):
%   帧起点对齐误差(采样)、粗/精CFO估计误差与真值比对、精CFO可信度判据、
%   M序列导频采样对齐度、残余CFO最小二乘拟合、2D定时搜索(延迟x拉伸,
%   粗/精两级分别测量)、FSK帧头逐比特比对、DFE数据SER分段曲线、
%   CRC逐块通过模式、PLL相位轨迹统计、符号提取缺额
% =========================================================================
% 注意：不要写 clc; clear;

%% 1. 先执行发射端代码
fprintf('======================================================\n');
fprintf('>>> 正在调用发射端 main.m 生成测试波形，请稍候...\n');
% MODIFIED: 使用基准脚本所在目录定位三个模块，删除旧电脑绝对路径依赖。
projectRoot = fileparts(mfilename('fullpath'));
path_tx = fullfile(projectRoot, '1.transmitter');
addpath(genpath(path_tx));

run(fullfile(path_tx, 'main.m'));
% 保存发射端真实发送的块数作为真值比对
true_nBlk = N_blk;
true_symOut = symOut(:);
fprintf('发射帧生成完毕！帧长: %.2f 秒，真实数据块数: %d 块\n', length(txFrame)/Fs, true_nBlk);
fprintf('======================================================\n');

%% 2. 定义测试路径与场景
% MODIFIED: 发射端 main.m 含 clear，因此这里重新计算工程根路径。
projectRoot = fileparts(mfilename('fullpath'));
path_ch = fullfile(projectRoot, '2.channel');
path_rx = fullfile(projectRoot, '3.receiver');
addpath(genpath(path_ch));
addpath(genpath(path_rx));

scenarios = {
    struct('name', '01-理想基准线 (SNR 40dB, 无速度)', 'snr', 40, 'v', 0, 'tau', 0, 'pdb', 0),
    struct('name', '02-抗噪边界 (SNR 5dB, 无速度)', 'snr', 5, 'v', 0, 'tau', 0, 'pdb', 0),
    struct('name', '03-多普勒专项 (低速靠近 1.0 m/s)', 'snr', 30, 'v', 1.0, 'tau', 0, 'pdb', 0),
    struct('name', '04-多普勒专项 (高速靠近 3.0 m/s)', 'snr', 30, 'v', 3.0, 'tau', 0, 'pdb', 0),
    struct('name', '05-多普勒专项 (高速远离 -3.0 m/s)', 'snr', 30, 'v', -3.0, 'tau', 0, 'pdb', 0),
    struct('name', '06-抗多径专项 (轻度双径)', 'snr', 30, 'v', 0, 'tau', [0, 0.003], 'pdb', [0, -8]),
    struct('name', '07-抗多径专项 (典型浅水三径)', 'snr', 30, 'v', 0, 'tau', [0, 0.005, 0.012], 'pdb', [0, -5, -12]),
    struct('name', '08-抗多径专项 (严重四径)', 'snr', 30, 'v', 0, 'tau', [0, 0.004, 0.011, 0.022], 'pdb', [0, -3, -8, -15]),
    struct('name', '09-综合恶劣 A (15dB, 1.5m/s, 三径)', 'snr', 15, 'v', 1.5, 'tau', [0, 0.005, 0.012], 'pdb', [0, -5, -12]),
    struct('name', '10-综合恶劣 B (10dB, -1.5m/s, 四径)', 'snr', 10, 'v', -1.5, 'tau', [0, 0.004, 0.011, 0.022], 'pdb', [0, -3, -8, -15])
};

num_scenarios = length(scenarios);
results = cell(num_scenarios, 1);

%% 3. 自动化遍历执行
for i = 1:num_scenarios
    s = scenarios{i};
    fprintf('\n>>> 测试 %d/%d: %s\n', i, num_scenarios, s.name);
    close all;

    % 配置信道
    % MODIFIED: 必须走 profileOverrides。environmentProfile='stable' 会在
    % uwacoustic_channel 内部无条件覆盖 pathDelays/relativeVelocity/snrDb，
    % 直接赋值会被静默吃掉，导致 10 个场景全部退化成 stable。
    cfgChannel = default_uwacoustic_config(Fs);
    cfgChannel.profileOverrides = struct( ...
        'snrDb', s.snr, ...
        'relativeVelocity', s.v, ...
        'pathDelays', s.tau, ...
        'pathGainsDb', s.pdb, ...
        'pathPhases', zeros(1, numel(s.tau)));
    cfgChannel.randomSeed = i;

    [rxChannel, channelInfo] = uwacoustic_channel(txFrame, Fs, cfgChannel);

    % 清理接收端中间变量防污染（发射端真值 txFrame/symOut/N_blk/img_size/pad_len 不可清除）
    clear rxBpf bpfInfo syncResult infoLfm tempFrame infoCfo cfoHz trueFrameStartIdx rxFrameRaw ...
        metaBits imgInfo infoFsk DDCOUT ddcDelay basebandRough infoFine cfoFineHz basebandComp infoDop ...
        symEstOut dfeInfo dataSyms llrStream llrMatrix deinterleavedLlr decodedInfoBits decodedCrcBits ...
        crcInfo recoveredImage mseqSym;

    % 结构体记录详细诊断数据
    res = struct('sync', false, 'cfo_r', NaN, 'cfo_f', NaN, 'nBlk', NaN, ...
                 'mse_t', NaN, 'mse_d', NaN, 'crc_pass', 0, 'crc_total', 0, 'err_msg', '', ...
                 'trueCfo', NaN, 'alignErr', NaN, 'cfoRerr', NaN, 'cfoFerr', NaN, ...
                 'cfoFGarbage', false, 'fftPfDb', NaN, 'mseqAlignDb', NaN, 'mseqAlignDfeDb', NaN, ...
                 'resCfoLs', NaN, 'fskErr', NaN, 'fskNblkOk', false, ...
                 'tDlyA', NaN, 'tStrA', NaN, 'tScoreA', NaN, 'tEdgeA', false, ...
                 'tDlyB', NaN, 'tStrB', NaN, 'tScoreB', NaN, 'tEdgeB', false, ...
                 'tailDrift', NaN, 'ser', NaN, 'serSeg', [], 'serHead', NaN, 'serTail', NaN, ...
                 'evmDb', NaN, 'rotSegMax', NaN, 'procSym', NaN, 'symShort', NaN, ...
                 'pllStd', NaN, 'crcFirstFail', NaN, 'crcHead10', NaN, 'crcTail10', NaN, ...
                 'crcPatternVec', []);
    try
        % 静默运行接收端主脚本，避免被其本身的打印刷屏
        evalc('run(fullfile(path_rx, ''main.m''));');

        % 提取原有深层诊断数据（逐项保护：main.m 中途崩溃时仍保留已产生的诊断）
        res.sync = syncResult.detected;
        if res.sync
            try, res.cfo_r = cfoHz; catch, end             % 粗频偏估值
            try, res.cfo_f = cfoFineHz; catch, end         % 精频偏估值
            try, res.nBlk  = imgInfo.nBlk; catch, end      % FSK解出来的块数
            % 计算训练期最后 50 个点的平均 MSE，以及数据期最后 500 个点的平均 MSE
            try
                res.mse_t = 10*log10(mean(dfeInfo.errorMag(max(1, dfeInfo.lenTrain-50) : dfeInfo.lenTrain).^2) + 1e-10);
                res.mse_d = 10*log10(mean(dfeInfo.errorMag(end-min(500, length(dfeInfo.errorMag))+1 : end).^2) + 1e-10);
            catch, end
            try
                res.crc_pass = crcInfo.passedBlocks;
                res.crc_total = crcInfo.totalBlocks
                res.crcPatternVec = crcInfo.crcPass(:).';
            catch, end

            % ============================================================
            % 新增根因定位探针（每个探针独立 try/catch，单个失败不拖垮报告）
            % ============================================================
            res.trueCfo = 12000 * s.v / 1500;          % 真值：fc*v/c
            res.cfoRerr = res.cfo_r - res.trueCfo;     % 粗 CFO 估计误差
            res.cfoFerr = res.cfo_f - (res.trueCfo - res.cfo_r);  % 精 CFO 相对残余真值的误差
            res.cfoFGarbage = abs(res.cfo_f) > 500;    % 精 CFO 超出物理范围 -> 判为垃圾估计

            mseqSym = (2*mSequenceGen(10).' - 1);      % 本地 M 序列导频 ±1（不依赖接收端状态）

            % D1: 帧起点对齐误差（采样点）。真值 = 信道首径到达点 + 被多普勒压缩的首保护段
            try
                res.alignErr = (trueFrameStartIdx + bpfInfo.groupDelaySamples) ...
                             - (channelInfo.signalStartSample + ceil(960 / channelInfo.dopplerFactor));
            catch, end

            % D3/D4: 精 CFO 可信度 + M 序列导频采样对齐度（两级）+ 残余 CFO LS 拟合
            try
                res.fftPfDb = 20*log10(max(infoFine.spectrum(:)) / (median(infoFine.spectrum(:)) + eps) + eps);
                dm = infoFine.demod(:);
                res.mseqAlignDb = 20*log10(abs(sum(dm)) / (sum(abs(dm)) + eps) + eps);
                mStartIdx = 4800 + 960 + 38400 + 960 + 1;
                r2 = basebandComp(mStartIdx + 64 + (0:1022)*8);
                r2 = r2(:);  ms = mseqSym(:);   % 强制列向量，杜绝隐式扩展出矩阵
                res.mseqAlignDfeDb = 20*log10(abs(sum(r2 .* conj(ms))) / (sum(abs(r2)) + eps) + eps);
                ph = unwrap(angle(r2 .* conj(ms)));
                pfit = polyfit((0:1022)', ph, 1);
                res.resCfoLs = pfit(1) * Fs / (2*pi*8);   % 残余 CFO (Hz)
            catch ME1
                fprintf('  [诊断] D4 探针异常: %s\n', ME1.message);
            end

            % D6: 2D 定时搜索（延迟 x 拉伸），粗/精两级分别测量
            try
                [res.tDlyA, res.tStrA, res.tScoreA, res.tEdgeA] = timing_search(basebandRough, mseqSym, 8, 64);
            catch, end
            try
                [res.tDlyB, res.tStrB, res.tScoreB, res.tEdgeB] = timing_search(basebandComp, mseqSym, 8, 64);
                res.tailDrift = res.tDlyB + res.tStrB * (1023 + true_nBlk*3872) * 8;  % 预测帧尾漂移(采样)
            catch, end

            % D5: FSK 帧头逐比特比对（按 frameGenerate 打包格式重算真值）
            try
                expBits = [dec2bits_local(max(1,min(img_size(1),2^16-1)),16), ...
                           dec2bits_local(max(1,min(img_size(2),2^16-1)),16), ...
                           dec2bits_local(max(1,min(img_size(3),2^8-1)),8), ...
                           dec2bits_local(max(0,min(pad_len,2^20-1)),20), ...
                           dec2bits_local(max(1,min(N_blk,2^16-1)),16), zeros(1,4)];
                res.fskErr = sum(infoFsk.metaBits ~= expBits);
                res.fskNblkOk = isequal(imgInfo.nBlk, N_blk);
            catch, end

            % D7: DFE 数据符号 vs 发射端真值 symOut -> 总 SER + 10 分段曲线 + EVM + 逐段星座旋转
            try
                nsym = min(numel(dataSyms), numel(true_symOut));
                d = dataSyms(1:nsym); t = true_symOut(1:nsym);
                hardErr = (sign(real(d)) ~= sign(real(t))) | (sign(imag(d)) ~= sign(imag(t)));
                res.ser = mean(hardErr);
                nSeg = 10; segLen = floor(nsym / nSeg);
                res.serSeg = zeros(1, nSeg);
                rotSeg = zeros(1, nSeg);
                for q = 1:nSeg
                    idq = (q-1)*segLen+1 : q*segLen;
                    res.serSeg(q) = mean(hardErr(idq));
                    rotSeg(q) = angle(mean(d(idq) .* conj(t(idq))));
                end
                res.serHead = res.serSeg(1); res.serTail = res.serSeg(end);
                res.evmDb = 10*log10(mean(abs(d - t).^2) + eps);
                res.rotSegMax = max(abs(rotSeg));
                % DD 开关诊断: 区分"切换瞬间即错"与"渐进雪崩"
                res.serFirst100 = mean(hardErr(1:min(100, nsym)));
                res.ampFirst100 = mean(abs(d(1:min(100, nsym))));
            catch, end

            % D8/D10: 符号提取完整性 + PLL 相位轨迹
            try
                tot = 1023 + true_nBlk*3872;
                lastNz = find(dfeInfo.errorMag ~= 0, 1, 'last');
                if isempty(lastNz), lastNz = 0; end
                res.procSym = lastNz; res.symShort = tot - lastNz;
                pp = dfeInfo.pllPhase(dfeInfo.lenTrain+1:end);
                res.pllStd = std(pp(pp ~= 0));
                res.fbImFrac = dfeInfo.fbImFrac;   % F4诊断: 训练末 Im(W_fb) 能量占比
            catch, end

            % D9: CRC 逐块通过模式
            try
                pass = crcInfo.crcPass;
                res.crcPatternVec = pass(:).';
                f = find(~pass, 3);
                if ~isempty(f), res.crcFirstFail = f(1); else, res.crcFirstFail = 0; end
                res.crcHead10 = sum(pass(1:min(10,numel(pass))));
                res.crcTail10 = sum(pass(max(1,numel(pass)-9):end));
            catch, end
        end
    catch ME
        res.err_msg = ME.message;
        fprintf('  [X] 崩溃: %s\n', ME.message);
    end

    results{i} = res;
end

%% 4. 原有诊断报告（保持不变）
fprintf('\n\n=========================================================================================================\n');
fprintf('                                     系统性能深度诊断摸底报告\n');
fprintf('=========================================================================================================\n');
fprintf('%-40s | %-4s | %-8s | %-8s | %-5s | %-8s | %-8s | %-8s\n', ...
        '测试场景', '同步', '粗CFO', '精CFO', '解出块', 'MSE(训)', 'MSE(数)', 'CRC通过率');
fprintf('---------------------------------------------------------------------------------------------------------\n');
for i = 1:num_scenarios
    r = results{i};
    if r.sync
        cfo_r_str = sprintf('%6.1f', r.cfo_r);
        cfo_f_str = sprintf('%6.1f', r.cfo_f);
        nblk_str  = sprintf('%4d', r.nBlk);
        mset_str  = sprintf('%6.1f', r.mse_t);
        msed_str  = sprintf('%6.1f', r.mse_d);
        crc_str   = sprintf('%2d/%2d', r.crc_pass, r.crc_total);
        sync_str  = '成功';
    else
        sync_str  = '失败';
        cfo_r_str = '   N/A'; cfo_f_str = '   N/A'; nblk_str = '  N/A';
        mset_str  = '   N/A'; msed_str  = '   N/A'; crc_str  = '   N/A';
    end

    % 若FSK解出的块数与真实块数不符，标记为警告 (!)
    if r.sync && r.nBlk ~= true_nBlk
        nblk_str = [nblk_str, '!'];
    else
        nblk_str = [nblk_str, ' '];
    end

    fprintf('%-40s | %-4s | %-8s | %-8s | %-5s | %-8s | %-8s | %-8s\n', ...
            scenarios{i}.name, sync_str, cfo_r_str, cfo_f_str, nblk_str, mset_str, msed_str, crc_str);
end
fprintf('=========================================================================================================\n');
fprintf('注: "解出块" 带 "!" 表示 FSK 帧头解调产生的块数与真实值不符。\n');

%% 5. 新增：根因定位深度诊断报告
fprintf('\n\n=========================================================================================================\n');
fprintf('                      根因定位深度诊断报告 (v2) — 表A: 同步/频偏/定时\n');
fprintf('=========================================================================================================\n');
fprintf('%-40s | %-7s | %-7s | %-8s | %-8s | %-8s | %-11s | %-8s\n', ...
        '测试场景', '对齐(点)', '粗CFO误', '精CFO误', '精估峰底', 'mseq对齐', '定时(延/伸)', '尾漂(符号)');
fprintf('---------------------------------------------------------------------------------------------------------\n');
for i = 1:num_scenarios
    r = results{i}; s = scenarios{i};
    try
        if ~r.sync
            fprintf('%-40s | 同步失败\n', s.name);
            continue;
        end
        alignStr = fmt(r.alignErr, '%.1f');
        cfoRStr  = fmt(r.cfoRerr, '%+.1f');
        cfoFStr  = fmt(r.cfoFerr, '%+.1f');
        if r.cfoFGarbage, cfoFStr = [cfoFStr, '!']; end
        pfStr    = fmt(r.fftPfDb, '%.1f');
        mseqDb   = min(min(r.mseqAlignDb), min(r.mseqAlignDfeDb));
        mseqStr  = fmt(mseqDb, '%.1f');
        tStr = 'N/A';
        if isscalar(r.tDlyB) && isfinite(r.tDlyB), tStr = sprintf('%+.1f/%.1e', r.tDlyB, r.tStrB); end
        tailStr  = fmt(r.tailDrift/8, '%.1f');
        fprintf('%-40s | %-7s | %-7s | %-8s | %-8s | %-8s | %-11s | %-8s\n', ...
                s.name, alignStr, cfoRStr, cfoFStr, pfStr, mseqStr, tStr, tailStr);
    catch MEA
        fprintf('%-40s | 行输出异常: %s\n', s.name, MEA.message);
    end
end
fprintf('=========================================================================================================\n');

fprintf('\n=========================================================================================================\n');
fprintf('                      根因定位深度诊断报告 (v2) — 表B: 解调/均衡/译码\n');
fprintf('=========================================================================================================\n');
fprintf('%-40s | %-7s | %-8s | %-8s | %-8s | %-7s | %-8s | %-8s | %-9s\n', ...
        '测试场景', 'FSK误bit', '总SER', '首段SER', '尾段SER', 'EVM(dB)', '旋转max', '符号缺', 'CRC模式');
fprintf('---------------------------------------------------------------------------------------------------------\n');
for i = 1:num_scenarios
    r = results{i}; s = scenarios{i};
    try
        if ~r.sync
            fprintf('%-40s | 同步失败\n', s.name);
            continue;
        end
        fskStr = fmt(r.fskErr, '%d');
        if ~isnan(r.fskErr) && ~r.fskNblkOk, fskStr = [fskStr, '!']; end
        serStr   = fmt(r.ser, '%.2e');
        headStr  = fmt(r.serHead, '%.2e');
        tailStr  = fmt(r.serTail, '%.2e');
        evmStr   = fmt(r.evmDb, '%.1f');
        rotStr   = fmt(r.rotSegMax, '%.3f');
        shortStr = fmt(r.symShort, '%d');
        crcPatternStr = crc_pattern(r.crcPatternVec);
        fprintf('%-40s | %-7s | %-8s | %-8s | %-8s | %-7s | %-8s | %-8s | %-9s\n', ...
                s.name, fskStr, serStr, headStr, tailStr, evmStr, rotStr, shortStr, crcPatternStr);
    catch MEB
        fprintf('%-40s | 行输出异常: %s\n', s.name, MEB.message);
    end
end
fprintf('=========================================================================================================\n');
fprintf('注: "精CFO误!" 表示精 CFO 为垃圾值并被盲目应用；"FSK误bit!" 表示 nBlk 字段解错；\n');
fprintf('    "定时(延/伸)" 为 2D 搜索得到的最佳延迟偏移(采样)/拉伸残差(相对符号网格)；\n');
fprintf('    "mseq对齐" 取粗/精两级对齐度(dB)的较差者，<-6dB 表示导频采样已错位；\n');
fprintf('    "CRC模式" 中 #=通过, -=失败(逐块)。\n');

%% 6. 失败场景根因判读
fprintf('\n=========================================================================================================\n');
fprintf('                                     失败场景根因判读\n');
fprintf('=========================================================================================================\n');
for i = 1:num_scenarios
    r = results{i}; s = scenarios{i};
    if r.sync && r.crc_pass == r.crc_total
        continue;   % 全通过场景跳过
    end
    fprintf('\n[%s]\n', s.name);
    if ~r.sync
        fprintf('  判读: 同步失败(LFM 未检出) -> 检查门限与 LFM 匹配模型\n');
        continue;
    end
    if isfield(r,'fbImFrac') && isfinite(r.fbImFrac)
        fprintf('  F4诊断: 训练末 Im(W_fb) 能量占比 = %.1f%% (实导频≈0%%, 复导频应显著升高)\n', r.fbImFrac*100);
    end
    if isfield(r,'serFirst100') && isfinite(r.serFirst100)
        fprintf('  DD开关诊断: 前100符号SER = %.2f (渐进雪崩应≈0), 前100符号平均幅度 = %.3f (正常≈0.707)\n', ...
                r.serFirst100, r.ampFirst100);
    end
    hints = {};
    if isfinite(r.alignErr) && abs(r.alignErr - 80) >= 4   % 基线 80 = BPF 群延迟
        hints{end+1} = '帧起点错位(>=4采样): LFM同步峰值模型与宽带多普勒不符';
    end
    if r.cfoFGarbage
        hints{end+1} = '精CFO估计失控且被盲目应用(第二次dopplerCompensate把时间轴拉坏)';
    end
    if isfinite(r.resCfoLs) && abs(r.resCfoLs) > 2
        hints{end+1} = sprintf('进DFE前残余CFO %.1f Hz 远超PLL跟踪能力(~0.1Hz)', r.resCfoLs);
    end
    if isscalar(r.tDlyB) && isfinite(r.tDlyB) && (abs(r.tDlyB) > 4 || abs(r.tStrB) > 1e-3)
        hints{end+1} = '符号定时网格漂移(固定网格无跟踪,P0-1缺陷)';
    end
    if r.tEdgeB
        hints{end+1} = '定时搜索在边界截断 -> 时间轴可能已被严重拉坏';
    end
    if isscalar(r.mseqAlignDfeDb) && isfinite(r.mseqAlignDfeDb) && r.mseqAlignDfeDb < -6
        hints{end+1} = 'M序列导频采样错位(<-6dB) -> DFE训练输入已损坏';
    end
    if isfinite(r.serHead) && isfinite(r.serTail) && r.serTail > 5*r.serHead
        hints{end+1} = '帧尾SER显著恶化 -> 定时漂移特征(尾部块先死)';
    end
    if isfinite(r.serHead) && r.serHead > 0.01 && r.mse_t < -15
        hints{end+1} = '训练收敛但DD数据段失败 -> 判决反馈误差传播/均衡余量不足';
    end
    if isfinite(r.symShort) && r.symShort > 100
        hints{end+1} = sprintf('符号提取缺额 %d -> 帧尾截断(MSE(数)=-100dB伪影的来源)', r.symShort);
    end
    if isempty(hints)
        hints{end+1} = '无明显定时/同步异常 -> 重点怀疑 SNR 不足、均衡能力或 LDPC 软信息尺度';
    end
    for k = 1:numel(hints)
        fprintf('  - %s\n', hints{k});
    end
end
fprintf('=========================================================================================================\n');

%% ---------------- 局部函数 ----------------
function bits = dec2bits_local(val, nbits)
% 与 frameGenerate.dec2bits 一致：MSB 优先
bits = zeros(1, nbits);
for m = 0:nbits-1
    bits(nbits - m) = mod(floor(val / (2^m)), 2);
end
end

function [dbest, ebest, scoreDb, hitEdge] = timing_search(bb, mseqSym, L, tap_half)
% 2D 定时搜索：在基带信号 bb 的 M 序列段上，联合搜索
%   延迟偏移 c0(相对固定网格峰值位置 tap_half+1) 与 符号间距拉伸残差 e
%   使采样序列与本地 M 序列 ±1 的相关最大。
% 输出: dbest 延迟偏移(采样), ebest 拉伸残差(无量纲), scoreDb 峰值相关(dB),
%       hitEdge 搜索是否撞到网格边界(说明时间轴可能已被严重破坏)
dbest = NaN; ebest = NaN; scoreDb = -inf; hitEdge = false;
if isempty(bb), return; end
mLen = numel(mseqSym);
span = mLen*L + 2*tap_half;
mStartIdx = 4800 + 960 + 38400 + 960 + 1;   % 与接收端一致
winHalf = 128;
i0 = max(1, mStartIdx - winHalf);
i1 = min(numel(bb), mStartIdx + span + winHalf - 1);
if i1 - i0 + 1 < span, return; end
win = bb(i0:i1);
tAxis = (0:numel(win)-1).';
c0Grid = (tap_half+1-20) : 0.5 : (tap_half+1+20);
eGrid  = linspace(-0.002, 0.002, 81);
base0 = (0:mLen-1).';
best = -inf;
for e = eGrid
    base = base0 * (L*(1+e));
    for c0 = c0Grid
        p = c0 + winHalf + base;   % win 内坐标
        if p(1) < 1 || p(end) > numel(win), continue; end
        x = interp1(tAxis, win, p, 'linear', NaN);
        s = abs(x.' * mseqSym(:)) / (norm(x) * norm(mseqSym(:)));
        if s > best
            best = s; dbest = c0 - (tap_half+1); ebest = e;
        end
    end
end
scoreDb = 20*log10(best + eps);
if abs(ebest) >= 0.002 - 1e-9, hitEdge = true; end
end

function s = fmt(v, f)
% 数值格式化：空/NaN/Inf 显示为 N/A；非标量显示 <vec 尺寸>（提示诊断量维度异常，便于定位）
if isempty(v)
    s = '     N/A';
    return;
end
if ~isscalar(v)
    s = sprintf('<vec %s>', mat2str(size(v)));
    return;
end
if ~isfinite(v)
    s = '     N/A';
    return;
end
s = sprintf(f, v);
end

function p = crc_pattern(passVec)
% CRC 逐块通过模式字符串: '#'=通过, '-'=失败
if isempty(passVec)
    p = '     N/A';
    return;
end
n = numel(passVec);
if n > 60
    p = sprintf('#%d/%d', sum(passVec ~= 0), n);
    return;
end
ch = repmat('-', 1, n);
ch(passVec ~= 0) = '#';
p = ch;
end
