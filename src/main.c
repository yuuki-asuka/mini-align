/* main.c —— CLI 入口与主循环（骨架完整，无需修改）
 * 用法: ./mini-align <ref.fa> <reads.fq> <out.sam>
 */
#include <stdio.h>
#include <stdlib.h>
#include "align.h"

static void usage(const char *p)
{
    fprintf(stderr, "用法: %s <ref.fa> <reads.fq> <out.sam>\n", p);
}

int main(int argc, char *argv[])
{
    if (argc != 4) { usage(argv[0]); return 1; }

    /* F1: 载入参考基因组 */
    Ref ref;
    if (fasta_load(argv[1], &ref) < 0)
        return 1;                          /* fasta_load 内部已打印 TODO/错误 */

    /* F2: 建 k-mer 索引 */
    KmerIndex *ix = index_build(&ref);
    if (!ix)
        return 1;

    FILE *out = fopen(argv[3], "w");
    if (!out) { perror(argv[3]); return 1; }
    sam_header(out, &ref);                 /* F2: @HD/@SQ/@PG 头部 */

    /* F1: FASTQ 流式逐条读取（长文件不爆内存） */
    FILE *fq = fopen(argv[2], "r");
    if (!fq) { perror(argv[2]); fasta_free(&ref); return 1; }

    Read r = {0};
    int nread = 0, nali = 0, st;
    while ((st = fastq_next(fq, &r)) == 1) {
        AlignResult a = align_read(&ref, ix, &r);
        sam_record(out, &ref, &r, &a);
        nread++;
        if (a.contig >= 0) nali++;
    }
    if (st < 0)
        fprintf(stderr, "[mini-align] FASTQ 格式错误，已停止（已处理 %d 条）\n", nread);

    fprintf(stderr, "[mini-align] reads=%d aligned=%d\n", nread, nali);

    fastq_free(&r);
    fclose(fq);
    fclose(out);
    index_free(ix);
    fasta_free(&ref);
    return 0;
}
