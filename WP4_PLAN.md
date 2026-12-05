# WP4：DFE 采样点级 8 相位链式锁定

> 文档约定：本项目计划统一放项目根目录；本文件为 WP4 计划。

## 目标

把 v=+1 / v=+3 全图从 **396/527、401/527** 拉到 **527/527**，同时保持 stable、v=−3 的 527/527 不退化。

根因（实测）：残余 α 误差约 2e-7~3.6e-7，380.76 s 全帧累计 **5.8~6.6 采样 = 0.72~0.82 符号**；当前 `dfe_rls_pll.m` 用全帧唯一相位 `symbols=matched(sampleStart:L:end)`，块搜索只能整符号平移，无法纠正 0~7 的亚符号相位，失败从第 220/221 块开始。

方案：保留 8 倍过采样 `matched`，每块在采样点域搜索块起点（±8 采样，首块 ±16），选导频相关最大的 8 相位之一，再按 L=8 抽取 4320 个符号送入现有均衡器。**不引入 Farrow/块内插值。**

## 范围

- 唯一改动文件：`E:/clh/v1水声优化/v1/3.receiver/dfe_rls_pll.m`
- 不改：`main.m`、`dopplerCompensate.m`、`compCfoSync.m`、帧格式、`benchmark_rx_performance.m`
- 不改输出契约：`symEstOut` 仍为 `1023 + nBlk*3872`

## 索引与单位

| 量 | 值 |
|---|---|
| `L` | 8 采样/符号 |
| `guardLen / pilotLen / dataPerBlock` | 192 / 256 / 3872 符号 |
| `blockSymbolCount` | 4320 符号 |
| `blockSampleSpan` | 34560 采样 |
| `sampleStart` | 8377（首块 guard 首符号峰） |
| 首块 `nominalSampleStart` | `sampleStart` |
| 后续 `nominalSampleStart` | `prevSampleStart + blockSampleSpan` |
| 绝对 `absoluteNominalSample` | `sampleStart + (blockIndex-1)*blockSampleSpan` |
| 块抽取 | `matchedFull(bestSampleStart + (0:4319)*L)` |
| 块尾检查 | `bestSampleStart + 4319*L <= numel(matchedFull)` |

## 搜索设计

- 候选：采样点逐点，`d = 0, +1, -1, +2, -2, ...`，跟踪块 ±8（17 个），首块 ±16（33 个）。
- 导频偏移：`pilotOffsetSamples = guardLen*L = 1536`。
- 导频取样：`candidateSampleStart + 1536 + (0:pilotLen-1)*L`。
- 打分：
  `rho = |sum(seg.*conj(pilot))| / (norm(seg)*norm(pilot)+eps)`
  `score = rho * (1 - 0.05*|d|/searchHalfSamples)`
- 并列时按 `|d|` 递增遍历 + 严格大于，偏向 nominal。
- 不用 ±24：会跨 3 个符号，整数符号延迟的多径会产生等高峰，可能锁到延迟路径。

## 三级回退

| 级别 | 条件 | 动作 | flag |
|---|---|---|---|
| 主搜 | 总是执行 | nominal ±8（首块 ±16） | 0 |
| 回退 | `bestScore < 0.5` | 围绕 `absoluteNominalSample ±16` 重搜，取更优 | 1 |
| 保底 | 回退后仍 `< 0.35` | `bestSampleStart = nominalSampleStart`，不把假峰写入链 | 2 |
| 防跑飞 | `abs(bestSampleStart - absoluteNominalSample) > 128` | 强制回绝对 nominal | 3 |

低分块仍照常抽取 `block` 并写入 `dataOut`，不跳过任何块，保证输出长度不变。

## 保留不变

- L15-24 帧首 m 序列锁定保留；加注释说明它只做帧级粗对齐，数据相位由逐块搜索决定。
- L36 保留 `symbols=matchedFull(sampleStart:L:end)`，仅用于 `dfeInfo.sampledSymbols` 兼容/对照，不参与均衡。
- L74-102 均衡器训练/数据循环、`blockOffset`、`blockError`、`dataOut` 全部不动。
- `dfeInfo` 原有字段语义与长度不变，只新增字段。

## 参数表

| 参数 | 值 |
|---|---|
| 跟踪搜索半窗 | 8 采样 |
| 首块搜索半窗 | 16 采样 |
| 候选步长 | 1 采样 |
| 导频相关长度 | 256 符号 |
| 距离惩罚 | 边缘 5% |
| 回退阈值 | 0.5 / 0.35 |
| 绝对重搜窗 | ±16 采样 |
| 防跑飞界限 | 128 采样 |

## 实施步骤（按当前行号）

| 步骤 | 位置 | 改动 |
|---|---|---|
| S1 | L36 | 保留 `sampleStart`；新增 `matchedFull=matched`；保留 `symbols` 兼容网格 |
| S2 | L45 后 | 预分配 `sampleStartPerBlock/pilotScorePerBlock/timingDriftPerBlock/timingFallbackFlag` |
| S3 | L48 | `prevBlockStart` → `prevSampleStart`；新增 `blockSymbolCount`、`blockSampleSpan` |
| S4 | L53-57 | 符号域 `nominal` → 采样域 `nominalSampleStart` + `absoluteNominalSample` + `searchHalfSamples` |
| S5 | L58-67 | 替换为采样域逐点搜索、归一化 rho、5% 距离惩罚、按 |d| 遍历 |
| S6 | L67 后 | 插入三级回退与 128 采样防跑飞 |
| S7 | L68 | `prevSampleStart=bestSampleStart`；写入 4 个诊断数组 |
| S8 | L69-71 | 采样域块尾检查；`block=matchedFull(bestSampleStart+(0:4319)*L)` |
| S9 | L74-102 | 不动 |
| S10 | L106-108 | `dfeInfo` 追加 `sampleStartPerBlock/pilotScorePerBlock/timingDriftPerBlock/timingFallbackFlag/sampleStride/blockSampleSpan` |
| S11 | L114 | 打印回退块数与漂移范围 |

## 验收

| 组 | 配置 | 通过标准 |
|---|---|---|
| A 小图 | 26 块，stable / v=1 / 3 / −3 | 26/26，fallback 全 0 |
| B 回归 | 全图 stable、v=−3 | 527/527 |
| C 主目标 | 全图 v=+1、v=+3 | 527/527 |
| D 多径 | benchmark 02/06/07/08 | 不低于改动前基线 |

必看指标：

1. `crcInfo.crcPass` 逐块模式，确认不再从第 220 块开始断。
2. `dfeInfo.timingDriftPerBlock` 近似直线，`max(abs(drift)) <= 16` 采样，斜率符号随速度方向。
3. `dfeInfo.pilotScorePerBlock` 中位数 ≥0.9、最小值 ≥0.6。
4. `dfeInfo.blockError` 全帧平坦，不再中段抬升。
5. 运行时间增量 <1%。

不要用 `dfeInfo.errorMag` / `pllPhase` 做验收：当前是全零占位，benchmark 的 MSE/pllStd 是伪值。

## 风险与 RTL

- 多径整数符号延迟：±8 窗 + 5% 距离惩罚偏向更早峰；用 06/07/08 验证。
- 误锁传播：三级回退 + 低分不更新链 + 128 采样防跑飞。
- 末块边界：保留 `dfe_rls_pll:ShortFramedData` 显式检查。
- RTL：不缓存整块 8 倍数据；只缓存 `guard+pilot` 窗口（448×8+16 ≈ 3600 复数，约 28.8 KB），选定相位后流式抽取数据；17 候选 ×256 复乘/块，占 34560 周期约 12.6%。
- 命名：新变量名全仓 0 命中；保持白盒、无工具箱。
- 输出规模不变，不触发 11/6 规则的“下游变更需上报”条款。

## 关键文件

- 主改：`E:/clh/v1水声优化/v1/3.receiver/dfe_rls_pll.m`
- 只读依赖：`3.receiver/main.m`、`compCfoSync.m`、`dopplerCompensate.m`、`lfm_sync.m`、`benchmark_rx_performance.m`
- 规则：`水声通讯机安排11月6日.txt`
