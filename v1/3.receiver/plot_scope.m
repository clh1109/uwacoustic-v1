function fig = plot_scope(Fs, varargin)
% PLOT_SCOPE 简易多通道示波器，支持 1~4 路一维信号的时域与频域对比
% 默认时域仅显示前 50ms，支持鼠标拖拽与滚轮缩放
% 输入:
%   Fs       - 系统采样率 (Hz)
%   varargin - 1 到 4 个一维信号向量
%
% 示例:
%   plot_scope(48000, txFrame, rxChannel, rxBpf, rxFrameRaw);

    %% 1. 输入参数校验
    num_signals = nargin - 1;
    if num_signals < 1 || num_signals > 4
        error('示波器仅支持同时输入 1 到 4 路信号。');
    end
    
    if isempty(Fs) || ~isscalar(Fs) || Fs <= 0
        error('Fs 必须为正数标量。');
    end
    
    %% 2. 界面初始化
    fig = figure('Name', '多通道示波器', 'Color', 'w', ...
                 'Position', [100, 100, 1200, 220 * num_signals]);
    t = tiledlayout(num_signals, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    ax_time = gobjects(num_signals, 1);
    ax_freq = gobjects(num_signals, 1);
    colors = lines(4);
    
    max_time_ms = 0; % 用于记录所有信号中的最大时长
    
    %% 3. 循环绘制每一路信号
    for i = 1:num_signals
        sig = varargin{i}(:); 
        
        sig_name = inputname(i+1);
        if isempty(sig_name)
            sig_name = sprintf('Signal %d', i);
        end
        
        % ==================== 时域绘制 ====================
        ax_time(i) = nexttile(2*i - 1);
        time_axis = (0:length(sig)-1).' / Fs * 1000; 
        
        % 更新最大时长记录
        if ~isempty(time_axis)
            max_time_ms = max(max_time_ms, time_axis(end));
        end
        
        if ~isreal(sig)
            plot(time_axis, real(sig), 'Color', colors(i,:), 'LineWidth', 0.8);
            hold on;
            plot(time_axis, imag(sig), 'Color', [0.7 0.7 0.7], 'LineWidth', 0.6, 'LineStyle', '--');
            if i == 1, legend('实部 (I)', '虚部 (Q)', 'Location', 'best'); end
        else
            plot(time_axis, real(sig), 'Color', colors(i,:), 'LineWidth', 0.8);
        end
        
        grid on;
        ylabel('幅度');
        title(sprintf('[%s] 时域波形', sig_name), 'Interpreter', 'none');
        if i == num_signals
            xlabel('时间 (ms)');
        end
        
        % ==================== 频域绘制 ====================
        ax_freq(i) = nexttile(2*i);
        
        sigLength = numel(sig);
        fftLength = 2^nextpow2(sigLength);
        window = 0.5 - 0.5 * cos(2 * pi * (0:sigLength - 1).' / sigLength); 
        fftSignal = fft(sig .* window, fftLength);
        isBaseband = ~isreal(sig);
        
        if isBaseband
            magnitude = abs(fftshift(fftSignal));
            frequency = (-fftLength / 2:fftLength / 2 - 1).' * Fs / fftLength;
        else
            halfLength = floor(fftLength / 2) + 1;
            magnitude = abs(fftSignal(1:halfLength));
            frequency = (0:halfLength - 1).' * Fs / fftLength;
        end
        
        magnitude = magnitude / max(magnitude + eps);
        spectrumDb = 20 * log10(magnitude + eps);
        
        plot(frequency / 1000, spectrumDb, 'Color', colors(i,:), 'LineWidth', 0.8);
        grid on;
        ylabel('幅度 (dB)');
        title(sprintf('[%s] 频域波形', sig_name), 'Interpreter', 'none');
        ylim([-80, 5]); 
        
        if isBaseband
            xlim([-Fs, Fs] / 2000);
        else
            xlim([0, Fs / 2000]);
        end
        
        if i == num_signals
            xlabel('频率 (kHz)');
        end
    end
    
    %% 4. 视图联动缩放与初始视窗设置
    linkaxes(ax_time, 'xy'); 
    linkaxes(ax_freq, 'x'); 
    
    % 核心修改：设置时域 X 轴初始范围为 0 到 50ms（或信号实际最大长度）
    initial_xlim = min(25, max_time_ms);
    xlim(ax_time(1), [0, initial_xlim]);
    
    sgtitle('YJLM 水声通信多通道示波器 (鼠标拖拽平移，滚轮缩放，Shift+滚轮横向滑动)');
end