/* fastq.c —— FASTQ 解析（F1，15 分的一半）
 * TODO: 实现 fastq_next。提示：
 *   1) 四行一组：@名称 / 序列 / '+' / 质量串（fgets 逐行）
 *   2) 序列与质量串等长校验，不等长返回 -1
 *   3) seq/qual 用 realloc 按需增长（Read.cap 记录容量），复用内存不每条释放
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "align.h"

int fastq_next(FILE *fp, Read *r)
{
    (void)fp; (void)r;
    fprintf(stderr, "[TODO] fastq_next(): 未实现 —— 四行一组：名称/序列/+/质量\n");
    return -1;
}

void fastq_free(Read *r)   /* 已给实现：seq/qual 由 fastq_next 管理 */
{
    free(r->seq);
    free(r->qual);
    r->seq = r->qual = NULL;
    r->cap = 0;
}
