/* main.c —— CLI 入口与主循环
 * 用法: ./mini-align <ref.fa> <reads.fq> <out.sam>
 *
 * 线程（加分项）: MINIALIGN_THREADS=N 开启 pthread 并行，默认 1
 *   —— 默认值就是单线程顺序执行，行为与课程骨架完全一致；
 *   N>1 时按 read 分块并行跑完整流水线（解析 → 比对 → 格式化），
 *   主线程按顺序落盘，输出与单线程逐字节相同。
 */
#include <stdio.h>
#include <stdlib.h>

#include "align.h"
#include "parallel.h"

static void usage(const char *p)
{
    fprintf(stderr, "用法: %s <ref.fa> <reads.fq> <out.sam>\n", p);
}

/* 读环境变量里的线程数，做合法化处理 */
static int env_threads(void)
{
    const char *s = getenv("MINIALIGN_THREADS");
    int t;

    if (!s || !*s)
        return 1;
    t = atoi(s);
    if (t < 1)
        t = 1;
    if (t > MAX_THREADS)
        t = MAX_THREADS;
    return t;
}

int main(int argc, char *argv[])
{
    Ref ref;
    KmerIndex *ix;
    FILE *out, *fq;
    Read r = {0};
    int nread = 0, nali = 0, st = 1;
    int threads;

    if (argc != 4) { usage(argv[0]); return 1; }

    /* F1: 载入参考基因组 */
    if (fasta_load(argv[1], &ref) < 0)
        return 1;

    /* F2: 建 k-mer 索引 */
    ix = index_build(&ref);
    if (!ix) {
        fasta_free(&ref);
        return 1;
    }

    out = fopen(argv[3], "w");
    if (!out) {
        perror(argv[3]);
        index_free(ix);
        fasta_free(&ref);
        return 1;
    }
    sam_header(out, &ref);                 /* F2: @HD/@SQ/@PG 头部 */

    threads = env_threads();

    if (threads > 1) {
        /* ---------- 多线程：按 read 分块，各线程自解析自比对自格式化 ---------- */
        if (align_file_parallel(&ref, ix, argv[2], out, threads, &nread, &nali) < 0)
            fprintf(stderr, "[mini-align] 并行比对有分段异常，已输出可完成部分\n");
        fprintf(stderr, "[mini-align] reads=%d aligned=%d threads=%d\n",
                nread, nali, threads);
    } else {
        /* ---------- 单线程：与课程骨架的原始主循环一致 ---------- */
        /* F1: FASTQ 流式逐条读取（长文件不爆内存） */
        fq = fopen(argv[2], "r");
        if (!fq) {
            perror(argv[2]);
            fclose(out);
            index_free(ix);
            fasta_free(&ref);
            return 1;
        }
        while ((st = fastq_next(fq, &r)) == 1) {
            AlignResult a = align_read(&ref, ix, &r);
            sam_record(out, &ref, &r, &a);
            nread++;
            if (a.contig >= 0)
                nali++;
        }
        if (st < 0)
            fprintf(stderr, "[mini-align] FASTQ 格式错误，已停止（已处理 %d 条）\n", nread);
        fprintf(stderr, "[mini-align] reads=%d aligned=%d\n", nread, nali);

        fastq_free(&r);
        fclose(fq);
    }

    fclose(out);
    index_free(ix);
    fasta_free(&ref);
    return 0;
}
