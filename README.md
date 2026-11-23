# mini-align —— 简化版三代测序比对器

> **Linux 编程基础 · 大作业**
> 读入 FASTA 参考基因组与 FASTQ 三代测序 reads，输出标准 SAM 格式的比对结果。

## 简介

mini-align 是一个 C 语言实现的极简三代测序比对器（minimap2 的教学版）：
对参考基因组建 k-mer 哈希索引，用"多种子投票 + 全长容错校验"把每条 read 定位到参考上，
并按 SAM 规范输出比对位置、正反链、错配数与比对质量。

实现的功能点：**F1** FASTA/FASTQ 解析、**F2** k-mer 索引 + 种子投票 + SAM 输出、
**F3** 容错比对（错配阈值 + `NM:i:` 标签）、**F4** 反向互补比对、
**F5** Shell 统计脚本、**F6** Makefile / git / Docker 工程化、**F7** 文档。

算法要点：15-mer 用 4 碱基 2bit 编码压成 30bit 整数做开放寻址哈希索引；
每条 read 取 8 个均分种子投票定位候选，失败时用至多 512 个稠密种子兜底；
候选位置做逐碱基全长校验，错配超过读长 10% 即否决。
在本仓库自带数据集上准确率 **100%**（含 18 条反向链 read），零编译告警。

## 构建

```bash
make            # 一键构建（gcc -Wall -Wextra -O2，零告警）
make test       # 生成测试数据 + 运行比对 + 准确率核对 + 规范检查
make clean      # 清理 build/ 与可执行文件
```

依赖：`gcc`、`make`、`bash`、`awk`（gawk/mawk 均可）。无第三方库。
`make` 默认用 `gcc`，也接受 `make CC=clang` 或环境变量 `CC`；
`make info` 可查看当前选用的编译器与来源（排查环境问题用）。

Docker 一键复现（镜像内含编译与测试全流程）：

```bash
docker build -t mini-align .
docker run --rm mini-align        # 容器内执行 make test
```

> 说明：开发机未安装 Docker，`docker build` 未实跑；但已用"只拷 Dockerfile 里 COPY 的文件"
> 的方式模拟镜像内 `/app` 并跑通 `make` 与 `make test`（10/10 通过），
> COPY 清单、awk 依赖、`data/` 自生成都已验证。见 lab-report.md 第 4.8 节。

## 用法

```bash
# 1) 生成测试数据（同 seed 完全可复现）
bash scripts/gen_data.sh data 42
#    -> data/ref.fa（参考 2 x 50kb） data/reads.fq（200 条 x 2000bp，5% 错误）
#    -> data/truth.tsv（真值表：read_id / contig / pos / strand）

# 2) 比对
./mini-align data/ref.fa data/reads.fq out.sam

# 3) 检查 SAM（分隔符必须是 Tab，行尾不能有 ^M）
cat -A out.sam | head

# 4) 自测准确率（F2 >= 90%、F3 >= 95%、反向链 >= 90%）
awk -f scripts/check_accuracy.awk data/truth.tsv out.sam

# 5) 统计（F5）
bash scripts/stats.sh out.sam
```

`stats.sh` 输出：

```
total_reads 200
aligned     200
unmapped    0
rate        100.00
per_contig  chr1 100
per_contig  chr2 100
```

调参（环境变量）：`REF_LEN` 参考长度、`N_CONTIG` contig 数、`READS` 条数、
`READ_LEN` 读长、`ERR_PM` 错误率（千分比）。压测示例：

```bash
REF_LEN=100000 READS=1000 bash scripts/gen_data.sh big 99
./mini-align big/ref.fa big/reads.fq big/out.sam
```

多线程（加分项，默认关闭，行为与单线程完全一致）：

```bash
MINIALIGN_THREADS=8 ./mini-align big/ref.fa big/reads.fq big/out.sam
bash scripts/bench.sh 4000      # 或 make bench：跑 1/2/4/8 线程对比 + 输出一致性校验
```

## 工程结构

```text
mini-align/
├── Makefile              # 构建 + test/clean；-MMD -MP 自动跟踪头文件依赖
├── Dockerfile            # ubuntu:24.04 + gcc/make，COPY 后 make，CMD make test
├── .dockerignore         # 不把 build/、data/、.git 打进镜像
├── .gitignore .gitattributes
├── include/
│   ├── align.h           # 课程给定的接口约定（未改动）
│   └── io_util.h         # 内部工具头：可增长缓冲 + 逐字符读行（fasta/fastq 共用）
├── src/
│   ├── main.c            # CLI 与主循环（课程骨架给定，未改动）
│   ├── fasta.c           # F1：多条 contig、任意换行、名称取第一个字段
│   ├── fastq.c           # F1：流式四行读取、序列/质量等长校验、内存复用
│   ├── index.c           # F2：2bit 编码 + 开放寻址哈希 + 命中链表
│   ├── align.c           # F2/F3/F4：种子投票、两级种子、容错校验、反向互补
│   └── sam.c             # F2：@HD/@SQ/@PG 头与 11 字段记录，反向链出反向互补
├── scripts/
│   ├── gen_data.sh       # 数据模拟器（课程提供）
│   ├── check_accuracy.awk# 准确率核对（课程提供）
│   └── stats.sh          # F5：grep/awk/sort 统计比对率与各 contig 条数
├── tests/test.sh         # 冒烟 + 规范测试：SAM 规范、异常输入、数据可复现
└── data/                 # gen_data.sh 产物（.gitignore 排除）
```

## 性能数据

Windows 11 / gcc 16.2 / `-O2`，单线程，单次运行包含"载入参考 + 建索引 + 全部比对 + 写 SAM"：

| 参考规模 | 读长 | reads 数 | 耗时 | 准确率 |
|---|---|---|---|---|
| 2 x 50kb | 2000bp | 200 | 109 ms | 100.00% |
| 2 x 50kb | 2000bp | 500 | 146 ms | 100.00% |
| 2 x 50kb | 2000bp | 1000 | 192 ms | 100.00% |
| 2 x 100kb | 2000bp | 1000 | 203 ms | 100.00% |
| 2 x 50kb | 500bp | 500 | 107 ms | 100.00% |

多线程（2 x 100kb 参考、4000 条 2000bp read；`MINIALIGN_THREADS=N`）：

| 线程数 | 耗时 | 加速比 | 输出与单线程 |
|---|---|---|---|
| 1 | 512 ms | 1.00x | — |
| 2 | 599 ms | 0.86x | 逐字节一致 |
| 4 | 410 ms | 1.25x | 逐字节一致 |
| 8 | 300 ms | 1.70x | 逐字节一致 |

加速比受限的根因是 Amdahl：约 150ms 是串行的"进程启动 + FASTA 载入 + 建索引"，
可并行部分约 360ms；8 线程理论下限约 195ms（2.6x），实测 300ms、效率约 65%
（解析与比对都是内存带宽密集型）。2 线程出现抖动与本机 18 逻辑核的混合架构调度有关。

> 参考规模翻倍只增加约 11ms（索引 O(n)，装载因子固定 0.5）；1000 条 read 用 192ms，
> 远低于验收脚本 60s 的时限。
>
> **在真实 Linux（Ubuntu 20.04 / gcc 9.4）上更快**：1000 条 read 仅 **28ms**，
> 2×100kb + 1000 条 35ms；同一份代码在 Linux 上 `make` 零告警、`make test` 10/10、
> 三个隐藏 seed 均 100/100。Windows 慢 3~4 倍是进程启动与 MSYS 文件层开销，不是算法差异。
> 详见 lab-report.md 第 4.11 节。

## 已知边界（跑之前先看这条）

**`N_CONTIG >= 3` 时准确率会掉到 1/N，这不是本程序的问题。**
课程给的 `scripts/gen_data.sh` 在切 contig 时，前 N−1 条都用 `head -c $SPLIT` 从文件头取，
于是 chr1 = chr2 = ... = chr_{N−1}（序列完全相同），只有最后一条才是真正不同的片段。
这些 contig 上的 read 在参考上有多个同分位置，`truth.tsv` 却只认其中一个名字，真值不可达。

此时本程序的输出是符合 SAM 语义的：歧义 read 一律 `MAPQ=20`（多命中），
唯一位点才是 `MAPQ=60`。默认 `N_CONTIG=2`（教师验收脚本用的值）不会触发该缺陷。

另外 `ERR_PM=100`（10% 错误率）是阈值边界：2000bp 允许 200 处错配，
而 10% 错误率的期望错配数正好是 200，约一半 read 会越过阈值（实测 52%）。
题目数据是 5%，8% 时仍是 100%。详见 lab-report.md 第 4.7 节。

## 作者与分工

| 成员 | 学号 | 负责部分 |
|---|---|---|
| XXX（待填） | 2023XXXXXX（待填） | 索引与比对算法（src/index.c、src/align.c）、性能压测与答辩 |
| —（待填） | — | 数据解析与 SAM 输出（src/fasta.c、src/fastq.c、src/sam.c） |
| —（待填） | — | 工程化与文档（Makefile、Docker、scripts/stats.sh、README/报告） |

> 小组按 ≤3 人规模登记，成员与学号在提交前由组长补齐。

### AI 参与说明（按课程 W11 政策）

- 本项目使用 AI 助手辅助开发：`src/*.c`、`scripts/stats.sh`、`tests/test.sh` 的初版代码
  由 AI 生成，随后由本人逐行审阅、修改并通过 `make test` 与 `verify_project.sh` 验收。
- 索引结构（2bit 编码 + 开放寻址 + 命中链表）、种子投票的反推公式
  `start = pos - off`、两级种子策略、反向链的 SEQ/QUAL 处理，均已人工推演并能在答辩中逐行讲清。
- 所有 AI 参与部分在 CHANGELOG.md 与 lab-report.md 中同步注明。
