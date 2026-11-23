/* parallel.h —— pthread 按 read 分块并行（加分项）
 *
 * 设计要点：
 *   1) reads 之间完全独立，天然可按 read 分块。把 FASTQ 文件按字节切成 N 段，
 *      每段边界对齐到"行首 '@'"（保证不会从半条记录开始）。
 *   2) 每个工作线程自己 fopen 同一路径 + fseek 到本段起点，独立完成
 *      "解析 → 比对 → 格式化 SAM 文本"整条流水线，产出写进自己的内存缓冲。
 *      —— 把解析和格式化也并行掉，才有真正的加速比（只并行比对部分，
 *         实测只能快 5%~10%，因为解析和写盘占大头，这是 Amdahl 定律）。
 *   3) 主线程等所有线程 join 后，按段号顺序把各段缓冲 fwrite 出去，
 *      所以 SAM 记录顺序与单线程逐字节一致（可直接 cmp 验证）。
 *   4) 全程只有只读共享（Ref、KmerIndex），无锁；线程创建失败时该段由
 *      主线程自己跑（降级而不是崩溃）。
 */
#ifndef PARALLEL_H
#define PARALLEL_H

#include <stdio.h>

#include "align.h"

#define MAX_THREADS 64   /* 线程数上限，防止 env 写进离谱的值 */

/* 多线程跑完整个比对流程：把 fq_path 按 read 分块交给 nthreads 个线程，
 * 记录文本按顺序写入 out。返回 0 成功；pnread / pnali 回传统计。 */
int align_file_parallel(const Ref *ref, const KmerIndex *ix, const char *fq_path,
                        FILE *out, int nthreads, int *pnread, int *pnali);

#endif /* PARALLEL_H */
