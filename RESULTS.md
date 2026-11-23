# 结果单 —— mini-align 基因组序列比对工具

> 课程：Linux 编程基础　　大作业：基因组序列比对工具 mini-align
> 组员：XXX、XXX、XXX（待填）　　提交日期：2026-11
> 仓库：`https://gitee.com/<用户名>/mini-align`　　tag：`v1.0-precise` / `v2.0-tolerant` / `final`

---

## 一、自动验收结果（教师脚本 `verify_project.sh`）

用**隐藏 seed 2024**（与学生开发集 seed 42 不同）跑出的结果：

| 项 | 分值 | 得分 | 判定依据 |
|---|---|---|---|
| F1 数据解析 | 15 | **15** | 200 条记录全部 ≥11 字段，`bad_format=0` |
| F2 索引 + 比对 + SAM | 25 | **25** | 准确率 100.00% 且 SAM 结构合法 |
| F3 容错比对 | 20 | **20** | 准确率 ≥95%（实测 100.00%） |
| F4 反向互补 | 10 | **10** | 反向链 100.0% (16/16) |
| F5 统计脚本 | 10 | **10** | `stats.sh` 输出 total_reads / aligned / rate / per_contig |
| F6 工程化 | 15 | **15** | 零告警(5) + Dockerfile/.dockerignore(5) + 提交数 ≥10(5) |
| F7 文档 | 5 | **5** | README 五要素、报告五段均无占位 |
| **小计** | **100** | **100** | `RESULT f1=15 f2=25 f3=20 f4=10 f5=10 f6=15 f7=5 total=100` |

加分项（教师人工核定）：**pthread 按 read 分块并行已实现**（8 线程 1.70x，输出与单线程逐字节一致）。

## 二、准确率

| 数据集 | reads | 比对数 | 位置准确率 | 正向链 | 反向链 |
|---|---|---|---|---|---|
| 开发集 seed 42 | 200 | 200 | **100.00%** | 100.0% (182/182) | 100.0% (18/18) |
| 隐藏集 seed 2024 | 200 | 200 | **100.00%** | 100.0% (184/184) | 100.0% (16/16) |
| 隐藏集 seed 777 | 200 | 200 | **100.00%** | — | — |
| seed 7 / 12345 / 999 | 各 200 | 全部 | **100.00%** | — | — |
| 压测 4000 条 | 4000 | 4000 | **100.00%** | 100.0% (3600/3600) | 100.0% (400/400) |

准确率定义（`check_accuracy.awk`）：`RNAME == 真值 contig` 且 `|POS − 真值| ≤ 2`。

## 三、性能（Windows 11 / gcc 16.2 / -O2，含载入+建索引+比对+写 SAM）

| 参考 | 读长 | reads | 单线程耗时 |
|---|---|---|---|
| 2 × 50kb | 2000bp | 200 | 109 ms |
| 2 × 50kb | 2000bp | 500 | 146 ms |
| 2 × 50kb | 2000bp | 1000 | 192 ms |
| 2 × 100kb | 2000bp | 1000 | 203 ms |
| 2 × 50kb | 500bp | 500 | 107 ms |

多线程（2 × 100kb，4000 条 read）：1 线程 512 ms → 4 线程 410 ms（1.25x）→ 8 线程 300 ms（**1.70x**）。
Amdahl 上限约 2.6x（串行部分含建索引约 150 ms）。验收脚本限时 60 s，实测余量约 300 倍。

## 四、工程指标

| 指标 | 要求 | 实际 |
|---|---|---|
| 编译告警 | `-Wall -Wextra` 零告警 | **0** |
| git 提交数 | ≥10 次规范提交 | **20+**（chore/feat/test/build/docs 前缀） |
| tag | 三个里程碑 | `v1.0-precise`(90.00%) → `v2.0-tolerant`(100%) → `final` |
| 自动化测试 | `make test` | **10 项全绿** |
| 换行与权限 | Linux 可直接运行 | 全 LF，脚本 `100755`（克隆后实测） |

## 五、复现步骤

```bash
git clone <仓库地址> && cd mini-align
make                                   # 零告警构建
bash scripts/gen_data.sh data 42       # 生成开发集（同 seed 完全可复现）
./mini-align data/ref.fa data/reads.fq out.sam
awk -f scripts/check_accuracy.awk data/truth.tsv out.sam   # 100.00%
bash scripts/stats.sh out.sam          # F5 统计
make test                              # 10 项测试
MINIALIGN_THREADS=8 ./mini-align data/ref.fa data/reads.fq out8.sam   # 加分项
bash scripts/bench.sh 4000             # 线程加速比 + 输出一致性
```

教师侧验收：

```bash
bash assets/verify_project.sh <工程目录> --seed 2024
```

## 六、独立审计（教师脚本看不到的部分）

`check_accuracy.awk` 只比较 `RNAME` 与 `POS`，不检查 SEQ 方向、QUAL、NM、CIGAR。
另写了一份 Python 版审计器（独立于 C 实现的第二套实现）补上这些检查：
FLAG 合法性与 MAPQ 取值、CIGAR 段长之和等于 SEQ 长度、**FLAG=16 时 SEQ 必须是反向互补且
QUAL 倒序**、**`NM:i:` 必须等于与参考逐位比较的真实错配数**、POS 不越界、未比对字段一致性、
头部 `@SQ` 的 `LN` 正确。

六组数据全部 **0 违规**：200 条默认集、4000 条（2×100kb）、500bp×300、6000bp×60（覆盖堆缓冲分支）、
错误率 8%、以及 8 线程输出。详见 lab-report.md 第 4.10 节。

## 七、真实 Linux 复验（WSL Ubuntu 20.04 / gcc 9.4.0 / make 4.2.1 / gawk 5.0.1）

按"老师拿到仓库的方式"部署后重跑：`make` **零告警**、`make test` **10/10**、
`verify_project.sh` 三个隐藏 seed（2024 / 31337 / 777）**均 100/100**、独立审计 **0 违规**、
准确率 200/500/1000 条均 **100.00%**、8 线程输出与单线程**逐字节一致**。

Linux 更快（原生路径，无 MSYS 文件层开销）：1000 条 read（2×50kb）**28 ms**，
2×100kb + 1000 条 **35 ms**；8 线程 35 → 28 ms（1.25x，总时间小、串行占比高的缘故）。

## 八、已知边界（如实说明）

1. **`N_CONTIG >= 3` 时准确率会掉到 1/N**，原因是课程 `gen_data.sh` 切 contig 时前 N−1 条都用 `head -c`
   从文件头取，导致 chr1 = chr2 = … 序列完全相同，truth 只认其中一个名字，真值不可达。
   此时本程序的输出符合 SAM 语义（歧义 read 标 `MAPQ=20`）。默认 `N_CONTIG=2` 不触发。
2. **`ERR_PM=100`（10% 错误率）是阈值硬边界**：2000bp 允许 200 处错配，而 10% 的期望错配数正好 200，
   约一半 read 越过阈值（实测 52%）。题目数据是 5%，8% 时仍 100%。
3. **Docker 未实跑**（开发机无 Docker）：已用「只拷 Dockerfile 里 COPY 的文件」模拟镜像内 `/app`，
   验证 `make` 与 `make test`（10/10）通过；镜像层本身建议在有 Docker 的机器上再确认一次。
