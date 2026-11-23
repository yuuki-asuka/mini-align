# Changelog

## v0.1.0 - 课程骨架
- 提供 include/align.h 接口约定与六个模块 TODO 桩，`make` 可直接编译通过
- CLI 主循环（main.c）已完整：解析参数 → 载入参考 → 建索引 → 逐条比对 → 输出 SAM
- 下一步：实现 F1 数据解析（fasta.c / fastq.c），见 lab-report.md 里程碑
