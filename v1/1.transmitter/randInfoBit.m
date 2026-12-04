function infoBit = randInfoBit(N_blk)
    % =========================================================================
    % 函数功能：随机生成适用于特定水声通信架构的比特流矩阵，用于系统调试
    % 输入：
    %   N_blk    - 需要生成的数据块总数 (整数)
    % 输出：
    %   infoBit  - 尺寸为 [3808-24, N_blk] 的随机比特矩阵 (由0和1组成)
    %将1个数据块传入infobit,在命令行窗口运行:
    % infoBit = randInfoBit(1);
    %将5个数据块传入infoBit,在命令行窗口运行:
    %infoBit = randInfoBit(5);
    % =========================================================================

    % 如果调用时没有传入参数，默认设定 N_blk 为 1
    if nargin < 1
        N_blk = 1; 
        fprintf('未指定数据块数量，默认 N_blk = 1\n');
    end

    % 依据系统架构，设定每个 block 包含 3808-24 个 bit
    block_size = 3808-24;

    % 使用 randi 函数直接生成 0 和 1 的均匀分布随机矩阵
    infoBit = randi([0, 1], block_size, N_blk);

    % 打印调试信息
    fprintf('随机比特流生成完成！\n');
    fprintf('数据块数量 (N_blk): %d\n', N_blk);
    fprintf('输出矩阵维度: [%d, %d]\n', size(infoBit, 1), size(infoBit, 2));
end