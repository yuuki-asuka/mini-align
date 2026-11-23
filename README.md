# mini-align —— 简化版三代测序比对器

> Linux 编程基础 · 大作业
> 一句话：读入 FASTA 参考基因组与 FASTQ 测序 reads，输出标准 SAM 格式比对结果。

## 简介
<!-- TODO：2~4 句。工具做什么？实现了哪些功能点（F1~F7）？算法要点（k-mer 索引/种子投票）？
     按课程 AI 政策注明 AI 参与的部分（生成后人工验收）。 -->

## 构建
```bash
make          # 一键构建（gcc -Wall -Wextra，零警告）
make test     # 生成测试数据 + 运行比对 + 准确率核对
make clean
```

## 用法
```bash
bash scripts/gen_data.sh data 42          # 生成测试数据 ref.fa / reads.fq / truth.tsv
./mini-align data/ref.fa data/reads.fq out.sam
cat -A out.sam | head                      # 检查分隔符必须是 Tab
awk -f scripts/check_accuracy.awk data/truth.tsv out.sam   # 自测准确率
bash scripts/stats.sh out.sam              # 统计（F5）
```

## 工程结构
<!-- TODO：目录树 + 每个模块一句话（参考 W9 README 五要素规范） -->

## 作者与分工
<!-- 姓名 / 学号；小组作业附分工表。AI 参与说明：例——
     "src/index.c 种子投票部分由 AI 生成，人工验收修改，对应 commit feat: index" -->
