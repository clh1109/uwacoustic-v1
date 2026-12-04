function [infoBit, N_blk, img_size, pad_len] = imageToInfoBit(image_path)
    % ========================================================================
    % 函数功能：将彩色图像转换为适用于特定水声通信架构的比特流矩阵
    % 输入：
    %   image_path - 彩色图片的路径 (例如 'coolLearn.png')
    % 输出：
    %   infoBit  - 尺寸为 [3808, N_blk] 的比特矩阵 (0和1)
    %   N_blk    - 包含的数据块总数
    %   img_size - 原始图像的尺寸 [M, N, 3]，后续用于接收端恢复图像(可以考虑是否需要将这个信息加入帧头中)
    %在命令行窗口运行下面这行代码，即可把coolLearn.png的图像转换成比特流，并传入infoBit这个变量中
    %[infoBit, N_blk, img_size，pad_len] = imageToInfoBit('coolLearn.png');
    % =========================================================================
    % 算法实现过程：
    % 彩色图片每个像素颜色都由红绿蓝三色的发光强度决定，强度范围[0,255]，
    % 如一个红色像素可以表示成[255,0,0],转换成二进制即[11111111,00000000,00000000]，
    % 把所有像素所有通道都转换成二进制，并把所有像素R通道拼在一起、所有像素G通道拼在一起、
    % 所有像素的B通道拼在一起，再把这R、G、B通道拼在一起，就完成了编码
    %把RGB通道首尾拼接后，每3808-24=3784个比特切分成一个数据块，最后一个数据块补0即可
    %我们验证一下算法是否实现：
    %coolLearn.png这个图像像素为198*419,每个像素3个通道，每个通道8比特，那么总共有
    %198*419*3*8=1991088个比特，末尾填充了3080个0，1991088+496=1994168个比特，
    % infoBit总共有(3808-24)*527=1994168个比特，与设想一致
    %这里每个数据块预留24个比特是为了后续给每个数据块末尾填充24位CRC校验码
    %填充24位CRC校验码后，每个数据块就是3808个比特了
    
    % 1. 读取图像并获取尺寸 (三维张量 I)
    img = imread(image_path);
    img_size = size(img);
    
    if length(img_size) == 2
        error('请提供彩色图像(RGB三通道)。');
    end

    % 2. 空间序列化：将 3D 矩阵展平为 1D 向量 V
    % MATLAB 默认按列展平，转为 double 类型防止后续计算溢出
    V = double(img(:)); 
    num_pixels = length(V);

    % 3. 十进制转二进制 (白盒映射)
    % 预分配内存，提升运行速度
    L_bit = num_pixels * 8;
    B = zeros(L_bit, 1);

    % 遍历每一个像素值，提取 8 个 bit (大端模式：MSB 存放在前面)
    idx = 1;
    for i = 1:num_pixels
        pixel_val = V(i);
        for m = 7:-1:0
            % 数学过程：(值 / 2^m) 向下取整，然后对 2 取余
            % 提取出单个比特 b_m
            B(idx) = mod(floor(pixel_val / (2^m)), 2);
            idx = idx + 1;
        end
    end

    % 4. 自适应分块与零填充 (Padding)
    % 适配发射端架构：每个 block 包含 3808-24 个 bit
    block_size = 3808-24;
    N_blk = ceil(L_bit / block_size);
    
    % 计算需要补充的 0 的个数
    pad_len = N_blk * block_size - L_bit;
    
    % 尾部补 0
    if pad_len > 0
        B = [B; zeros(pad_len, 1)];
    end

    % 将 1D 比特流重塑为 [3808-24, N_blk] 的矩阵
    % 注意：MATLAB 的 reshape 是按列填充的，这符合通信系统串行发送的逻辑
    % 第 1 列是第一个数据块，第 2 列是第二个数据块...
    infoBit = reshape(B, block_size, N_blk);

    % 打印信息以便调试
    fprintf('图像转换完成！\n');
    fprintf('原始图像尺寸: %d x %d x %d\n', img_size(1), img_size(2), img_size(3));
    fprintf('生成比特总数(含填充): %d bits\n', length(B));
    fprintf('填充了%d个0\n' ,pad_len);
    fprintf('输出矩阵维度: [%d, %d]\n', size(infoBit, 1), size(infoBit, 2));
end