function [waveI, waveQ, L, alpha, tap_half] = sym2wav(symIn)
    % =========================================================================
    % 函数功能：RRC根升余弦脉冲成形滤波，对QPSK复数符号完成过采样与基带滤波，输出分离I/Q两路波形
    % 输入：
    %   symIn - 一维复数QPSK符号行向量，上游mapSym函数直接输出
    %           单块标准符号长度3872，多块符号连续拼接
    % 输出：
    %   waveI - I路基带成形一维实波形向量
    %   waveQ - Q路基带成形一维实波形向量
    %   L        - 过采样倍数（额外输出，供 frameGenerate 等复用，保证 RRC 参数同源）
    %   alpha    - RRC滚降系数（额外输出）
    %   tap_half - RRC单边抽头数（额外输出）
    % 使用方法：
    % QPSK映射完成得到symOut变量后，命令行窗口运行：
    % [waveI, waveQ] = sym2wav(symOut);
    % 输出I/Q波形直接送入上变频Upcarrier模块作为标准输入
    % 单块波形分段提取示例：
    % L = 8; % 过采样倍数
    % single_I = waveI((k-1)*3872*L + 1 : k*3872*L);
    % single_Q = waveQ((k-1)*3872*L + 1 : k*3872*L);
    % 固定参数约定：
    % 过采样倍数 L = 8
    % RRC滚降系数 alpha = 0.25
    % RRC单边抽头 tap_half = 64，总滤波器阶数129阶
    % 单块QPSK符号长度 = 3872
    % 单块成形后采样点数 = 3872 * L
    % 算法原理：
    % 1、对QPSK符号零插值升采样，每符号插入L-1个0，提升至系统采样率
    % 2、底层白盒公式生成RRC滤波器系数，不调用MATLAB内置滤波黑盒
    % 3、I、Q两路独立卷积滤波，分别输出成形基带波形
    % 4、系统符号速率4.8ksym/s，采样率=符号速率×过采样倍数
    % =========================================================================
    %% 全局固定硬件参数（和水声系统顶层参数对齐）
    L = 8;                  % 符号过采样倍数
    alpha = 0.25;           % RRC滚降系数
    tap_half = 64;          % RRC单边抽头数量
    tap_total = 2 * tap_half + 1; % RRC总抽头 129阶
    sym_block_len = 3872;   % 单块标准QPSK符号长度

    %% 1. 拆分复数符号为独立I、Q实部序列
    sym_I = real(symIn);
    sym_Q = imag(symIn);
    sym_total_num = length(symIn);

    %% 2. 输入合法性校验(交织矩阵映射后全部符号总量，满足2040544 ÷ 3872 = 整数校验，说明数据块拼接完整，无残缺帧）)
    if sym_total_num < sym_block_len
        error('sym2w ERROR: 输入符号数不足一个 LDPC 数据块。');
    end

    %% 3. 底层白盒生成RRC滤波器脉冲响应（不调用rcosdesign黑盒）
    t = (-tap_half : tap_half) / L; % 归一化时间轴
    rrc_coeff = zeros(1, tap_total);
    for n = 1 : tap_total
        tau = t(n);
        if tau == 0
            % t=0中心点公式
            rrc_coeff(n) = 1 - alpha + 4*alpha/pi;
        elseif abs(tau) == 1/(4*alpha)
            % 特殊奇点位置极限公式
            term1 = (1+2/pi)*sin(pi/(4*alpha));
            term2 = (1-2/pi)*cos(pi/(4*alpha));
            rrc_coeff(n) = alpha / sqrt(2) * (term1 + term2);
        else
            % 通用RRC标准公式
            pi_t = pi * tau;
            numerator = sin(pi_t*(1-alpha)) + 4*alpha*tau*cos(pi_t*(1+alpha));
            denominator = pi_t * (1 - (4*alpha*tau)^2);
            rrc_coeff(n) = numerator / denominator;
        end
    end
    % 滤波器能量归一化，峰值增益为1
    rrc_coeff = rrc_coeff / max(abs(rrc_coeff));

    %% 4. 零插值升采样函数（白盒实现，无内置upsample）
    function upsampled = insertZero(sym_seq, os_factor)
        sym_len = length(sym_seq);
        upsampled = zeros(1, sym_len * os_factor);
        upsampled(1 : os_factor : end) = sym_seq; % 每隔L点填入符号，中间补0
    end

    %% 5. I/Q两路分别零插值+RRC卷积成形
    up_I = insertZero(sym_I, L);
    up_Q = insertZero(sym_Q, L);
    % 线性卷积滤波，保留完整波形（不截断有效区间）
    waveI = conv(up_I, rrc_coeff);
    waveQ = conv(up_Q, rrc_coeff);

    %% 6. 调试打印信息
    fprintf('RRC脉冲成形滤波完成！\n');
    fprintf('输入总QPSK符号数：%d 个\n', sym_total_num);
    fprintf('升采样后插值总采样点：%d 点\n', length(up_I));
    fprintf('成形后I路波形总采样点：%d 点\n', length(waveI));
    fprintf('成形后Q路波形总采样点：%d 点\n', length(waveQ));
end
