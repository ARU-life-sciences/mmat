# mmat 修改说明：FastGA 1.5.1 兼容与多线程优化

本文汇总当前工作区相对上游 `ARU-life-sciences/mmat` `v0.2.1`（提交 `9be7eee`）的全部修改，供代码审查和 Pull Request 使用。

## AI 辅助声明

本次修改由 AI 辅助完成，使用的 AI 工具和模型为：

- **Gemini 4 Carbon，最高思考等级**。
- **Kimi K3.1 Pro，max 思考等级**。

## 一、修改概览

本次改动主要包括四部分：

1. 将 `mmat align` 的默认对齐目标从 FastGA 1.2 升级为 FastGA 1.5.1，同时保留 `--fastga 1.2` 兼容模式。
2. 增加 FastGA 1.5 的软屏蔽、PAF `cs:Z:` 标签和相关命令行/API 能力。
3. 重写并扩展索引、种子合并、成链、局部比对、结果重放及输出阶段的多线程实现。
4. 增加版本回归、输出哈希、并行排序、软屏蔽和压力验证，保持不同线程数下的确定性输出。

默认行为使用 `FastgaVersion::V1_5`；需要复现旧结果时，可使用 `mmat align --fastga 1.2` 或 `mmat compat FastGA --fastga=1.2`。

## 二、FastGA 1.5.1 算法与计数兼容

### 索引与 syncmer

- 新增 FastGA 1.5.1 的 `TMap` 4-mer 排列及对应的 `(12,8)` closed syncmer 选择。
- FastGA 1.5 模式保留所有采样到的 40-mer，将频次过滤延后到 adaptive seed merge；FastGA 1.2 模式仍在索引阶段删除达到频次阈值的 40-mer。
- 索引条目重新布局：保存 40-mer 后缀、打包位置和软屏蔽前缀长度 `pbg`，同时保留分区排序和溢写磁盘能力。
- 增加 FastGA 1.5 `Sampled:` 计数及 `ktot` 计算；保留 1.2 的 `Kept` / `Dropped` 报告。

### Adaptive seed merge

- 实现 FastGA 1.5.1 的 `new_merge_thread` / `new_self_merge_thread` 行为，以及 1.2 的原有 merge 路径。
- 支持延后频次过滤、双向索引查询、最长公共前缀计算和软屏蔽过滤。
- 自比对使用 1.5 的规则，不再套用 1.2 的 4,096 项 ring-buffer 自配对行为；1.2 模式仍保留该历史行为。
- 保留 FastGA 按线程划分前缀并分别取整所导致的自比对 seed 计数差异。
- 1.5 的 `seeds per genome position` 使用第一套基因组 contig 总碱基数作为分母；1.2 保留原有计数口径。
- 支持 FastGA 1.5 中大于 255 的 `-f` 值；1.2 模式仍限制为 1–255。

### PAF、PSL 与计数输出

- FastGA 1.5 的 `dv:f:` 使用整数除法截断四位数字；1.2 继续使用四舍五入格式。
- 对齐 PAF 第 10、11 列、`df:i:`、反向链坐标、PSL block 及 `-v` 汇总输出。
- 保持 FastGA 单线程输出顺序作为 `mmat` 的确定性顺序；并行结果排序后与其一致。

## 三、软屏蔽与 BED 支持

新增 `src/align/mask.rs`，实现：

- 使用 FASTA 中小写区间作为隐式软屏蔽，对应 FastGA 的 `-M`。
- 使用 `--mask-query` 和 `--mask-target` 指定一个或多个 `.bed`、`.bed.gz` 或 `.bed.bgz` 文件。
- 合并同一序列上的重叠或相邻区间，并将序列坐标裁剪到各 contig。
- 在索引条目上计算 `pbg`，只过滤被掩码完全覆盖的 seed；频次统计在掩码过滤前完成。
- `mmat compat FastGA` 支持 `#`、`#mask.bed`、`-M` 和 `-L:<log>`；`.1ano` 文件会给出明确的不支持提示。

软屏蔽已与官方 FastGA 的**预建掩码 GIX**结果核对：隐式 FASTA 掩码和隐式+BED 并集的 PAF 与计数均一致。

## 四、CIGAR 与 `cs:Z:` 输出

- 新增 `CsTag::{None, Short, Long}` 和 `Alignment::cs_long`。
- 支持 FastGA `-paf[mxsS]*` 的 CIGAR/`cs` 组合，包括 `pafx`、`pafm`、`pafs`、`pafS`、`pafxs`、`pafmS` 等。
- 短 `cs` 使用 `:N` 表示匹配；长 `cs` 使用 `=ACGT...`；替换、插入和删除按 FastGA 的方向与碱基顺序输出。
- 支持反向链的序列反向互补和 PAF/PSL 坐标转换。
- `paf::Writer` 增加 `cs_tag`，保留原 `cs(bool)` 的短格式调用方式。
- 路径重建阶段复用 `cs` 所需的查询和目标序列缓冲区。

## 五、多线程与内存管理改造

### 通用并行排序

在 `src/par.rs` 中新增：

- 基于三向划分的并行不稳定排序，处理大量重复键并限制递归深度。
- 使用 `(key, original_index)` 的并行稳定排序，保证相等键仍按原始顺序排列。
- 并行 `sort_unstable` 和 `sort_by_key` 与标准库结果的对比测试。

### 索引扫描与种子合并

- 索引扫描改为动态任务分配，保留 contig 边界处的 syncmer 语义。
- 大型索引分区支持并行条目解码和 40-mer 重建。
- 大分区按 12-mer prefix panel 拆分，由多个线程协作完成 adaptive merge；小分区继续按内存限制调度。
- 保留内存不足时的磁盘溢写、结果计数和线程划分规则。

### 成链与大 contig pair 拆分

- bucket 的读取、排序和 contig-pair 组织可并行执行，并按 bucket 大小分配排序线程。
- 对超大 contig pair 新增 `SplitPair`：沿独立 triple 边界拆分 wave 任务，共享不可变解包序列。
- `CALL_PAST` 改为线程局部状态，避免共享 `Seq` 的线程互相影响。
- 对自比对跨主对角线、未知缓冲区尾部等依赖前序状态的情况，停止相关任务并按 FastGA 原顺序重放。
- 保留 FG-07/FG-08、缓冲区历史、去重、对齐计数和最终顺序。
- 增加种子向量回收、工作缓冲区复用和并行临时文件数，降低分配与 I/O 争用。

### 路径重建与输出

- A contig 的缓存改为每 contig 独立的 `Mutex<Weak<Vec<u8>>>`，减少不同 contig 之间的阻塞。
- PAF 普通输出按固定 chunk 并行生成，并由调用线程按原顺序写出。
- CIGAR、PSL 和 `cs` 输出继续使用有序并行路径重建。
- 临时 store 的文件数由 16 增至 64，并提高块大小上限，缓解高线程 I/O 竞争。

## 六、命令行与库 API

主要新增或调整：

- `mmat align --fastga 1.5|1.2`
- `mmat align -M` / `--soft-mask`
- `mmat align --mask-query FILE` / `--mask-target FILE`
- `mmat align -F paf[mxsS]*`
- `AlignOptions::{fastga, cs, soft_mask, mask_a, mask_b, implicit_mask}`
- `FastgaVersion`、`CsTag`、`Alignment::cs_long`、`paf::Writer::cs_tag`
- `mmat compat FastGA` 的 `-M`、`#`、`#mask.bed`、`-L:<log>` 和组合 PAF 参数。

以下功能仍按文档明确拒绝：对称 seeds `-S`、`.1aln`、`.1gdb`、`.gix`、`.1ano`，以及非默认的 `-l` / `-i`。`flate2` 改为运行期依赖，用于读取 gzip/BGZF BED 和测试数据。

## 七、主要修改文件

| 文件 | 内容 |
|---|---|
| `src/par.rs` | 并行排序、稳定顺序及通用调度 |
| `src/align/index.rs` | TMap、索引布局、并行扫描和条目构建 |
| `src/align/seeds.rs` | 1.5/1.2 adaptive merge、panel 拆分和计数 |
| `src/align/mask.rs` | 隐式/BED 掩码、区间并集和 `pbg` |
| `src/align/mod.rs` | 全流程并行调度、内存预算和结果重放 |
| `src/align/hits.rs` | 大 pair 拆分、wave 任务和顺序收尾 |
| `src/align/wave.rs` | 线程局部越界状态及原子化共享标记 |
| `src/align/realign.rs` | 每 contig 缓存和路径工作区复用 |
| `src/align/store.rs` | 可复用读取、更多临时文件和更大块 |
| `src/align/paf.rs` | 1.5 `dv`、CIGAR、CS、PSL 输出 |
| `src/alignment.rs`、`src/paf.rs` | 长短 CS API 和 writer 支持 |
| `src/bin/mmat/*.rs` | 新命令行、兼容参数和帮助文本 |
| `tests/align.rs`、内部测试模块 | 版本回归、哈希、软屏蔽和并行测试 |
| `fastga-1.5.1.patch` | 当前完整变更补丁文件 |

## 八、验证记录

已在 WSL Linux、Rust 1.91 环境完成：

- `cargo test --all-features --locked`：**142 项通过，4 项忽略**。
- release 构建及 FastGA、并行排序专项测试通过。
- 官方 FastGA 1.5.1 独立交叉验证：双基因组 8 种输出各 97 条、自比对 5 种输出各 501 条，排序后逐字节一致。
- 预建掩码 GIX 的 71 条结果、隐式+BED 并集的 51 条结果均与官方 FastGA 一致。
- 在 1、2、4、8、16、32、64、128 线程下验证 PAF、PAFX+CS、PSL 输出一致。
- 构造含 428,976 个 seeds、25 个 hits 的大 pair，验证拆分路径；16 和 32 线程各重复 20 次均只有一种输出。
- `--memory 1M` 落盘、默认 LSF 线程数和无效临时目录路径均通过检查。
- `git diff --check` 通过。

## 九、兼容边界与后续建议

- FastGA 的 fresh-FASTA 软屏蔽存在上游命令行差异：官方程序在新建索引时可能不会实际应用 `#` 掩码，而本实现会直接应用。若需要 bug-for-bug 复刻该行为，应在 `compat` 模式中单独定义策略；本实现与官方预建掩码 GIX 的结果一致。
- 自比对的 seed 计数按 FastGA 规则可随线程数变化，这是预期行为；PAF/PSL 内容保持确定。
- 当前验证以项目小型测试集、独立参考运行和构造压力用例为主。发布前仍建议运行原项目的真实大型基因组回归，测量各阶段耗时、峰值内存和并行加速比。
- 原 README 中的历史速度数据不应直接视为本版在 FastGA 1.5.1 下的新基准。
