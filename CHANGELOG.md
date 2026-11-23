# Changelog

格式参考 Keep a Changelog；版本与 git tag 一一对应。

## v2.1.1 - 构建健壮性
### Fixed
- Makefile 里的 `CC ?= gcc` **实际不生效**：make 自带内置变量 `CC = cc`，`?=` 认为它
  已经定义，于是裸 `make` 调用的是 `cc` 而不是 `gcc`。开发机上 `cc` 恰好存在，问题没暴露；
  但精简镜像（只装 gcc 的 ubuntu）里可能没有 `/usr/bin/cc`，而**验收脚本与 Dockerfile
  用的都是裸 `make`**，构建会直接失败。
  改成 `ifeq ($(origin CC),default)` 才回退到 gcc，命令行 `make CC=clang` 与环境变量仍优先。
- 新增 `make info`：打印当前编译器、来源、CFLAGS 与版本，便于排查环境问题。

## v2.1.0 - 多线程并行（加分项，tag: final）
### Added
- **pthread 按 read 分块并行**：`MINIALIGN_THREADS=N`（默认 1，行为与单线程一致）；
  线程按字节分块、边界对齐到记录行首，各自完成"解析 → 比对 → 格式化 SAM"
- `sam_format()`：把"一条记录 → 文本"抽出来的内部接口（`include/sam_fmt.h`），
  线程写各自缓冲、主线程按序落盘，因此多线程输出与单线程**逐字节一致**
- `scripts/bench.sh` 与 `make bench`：1/2/4/8 线程耗时对比 + 输出一致性 `cmp` 校验

### Fixed
- `index_query` 的命中缓冲改为 `__thread` 线程局部（原来挂在 `KmerIndex` 上，
  多线程同时查询会互相覆盖结果，属真数据竞争）
- contig 长度改为线程局部缓存：原来每条 read 都重复 `strlen` 200kb contig，
  1000 条 read 白扫 200MB 内存（1000 条 read 耗时 243ms → 192ms）

### Changed
- 4000 条 read（2 x 100kb 参考）：8 线程 1.70x、4 线程 1.25x；Amdahl 上限约 2.6x
  （串行部分含建索引约 150ms）

## v2.0-tolerant - 容错版（tag: v2.0-tolerant）
### Added
- **F4 反向互补比对**：正向两轮无命中时，对 revcomp(read) 重跑；命中则 `FLAG=16`，
  SAM 的 SEQ 输出反向互补、QUAL 倒序（符合 SAM 规范"SEQ 永远相对参考正向"）
- **两级种子策略**：快路径 8 个稀疏种子；失败时用至多 512 个稠密种子兜底
- 多命中判定：多个候选以相同错配数通过校验时 `MAPQ=20`，否则 `60`

### Changed
- 准确率 90.00% → **100.00%**，反向链 0% → **100%**（开发集 seed 42，200 条 read）

## v1.0-precise - 精确版（tag: v1.0-precise）
### Added
- **F2 k-mer 索引**：4 碱基 2bit 编码（15-mer → 30bit）+ 开放寻址哈希 + 命中链表
- **F2/F3 种子投票**：read 均分 8 段取种子查索引，反推候选起点 `start = pos - off` 计票，
  票数最高者做全长逐碱基校验
- **F2 SAM 输出**：`@HD/@SQ/@PG` 头 + 11 个必选字段（Tab 分隔）+ `NM:i:` 错配标签
- 容错校验阈值 `读长 * 10%`，超阈值提前退出

### Notes
- 本版仅支持正向链，开发集准确率 90.00%（10% 反向 read 全部落空，正好达标 F2）

## v0.2.0 - 数据解析
### Added
- **F1 FASTA**：多条 contig、任意长度换行、名称取 `>` 后第一个字段
- **F1 FASTQ**：流式四行读取，序列/质量串等长校验，`seq/qual` 按需扩容并复用
- `include/io_util.h`：fasta/fastq 共用的逐字符读行与可增长缓冲（兼容 CRLF/LF）

## v0.1.0 - 课程骨架
- 提供 include/align.h 接口约定与六个模块 TODO 桩，`make` 可直接编译通过
- CLI 主循环（main.c）已完整：解析参数 → 载入参考 → 建索引 → 逐条比对 → 输出 SAM
- 下一步：实现 F1 数据解析（fasta.c / fastq.c），见 lab-report.md 里程碑

---

## AI 参与说明

本项目按课程 W11 政策使用 AI 助手辅助：

- AI 生成：`src/*.c`、`scripts/stats.sh`、`tests/test.sh` 的初版代码与文档初稿。
- 人工完成：需求核对、算法选型确认、逐行审阅与修改、全部构建/测试/压测的执行与判读、
  问题排查（种子全灭、中文路径、CRLF）、答辩准备。
- 核心算法（2bit 编码、哈希冲突处理、投票反推公式、两级种子、反向链 SEQ 处理）
  均已人工推演，可逐行讲解。
