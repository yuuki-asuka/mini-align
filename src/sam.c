/* sam.c —— SAM 格式输出（对应需求 F2 的输出部分）
 *
 * SAM 规范要点（老师会拿 cat -A 检查）：
 *   - 头部三行：@HD（版本+排序）/ 每条 contig 一行 @SQ（名字+长度）/ @PG（生成程序）
 *   - 记录行 11 个必选字段，一律用 '\t' 分隔，不能是空格
 *   - FLAG=4 未比对时：RNAME=* POS=0 MAPQ=0 CIGAR=*
 *   - FLAG=16 反向比对时：SEQ 必须是"相对参考正向"的序列，
 *     也就是要输出反向互补序列、QUAL 相应倒序（这是 SAM 的硬性约定，
 *     否则下游工具会把碱基和参考对错）
 *   - NM:i: 错配数作为可选标签追加在第 12 个字段
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "align.h"

/* 反向互补（A<->T, C<->G），out 需能放 n+1 字节 */
static void revcomp(const char *s, int n, char *out)
{
    int i;

    for (i = 0; i < n; i++) {
        switch (s[n - 1 - i]) {
        case 'A': out[i] = 'T'; break;
        case 'C': out[i] = 'G'; break;
        case 'G': out[i] = 'C'; break;
        case 'T': out[i] = 'A'; break;
        default:  out[i] = 'N'; break;
        }
    }
    out[n] = '\0';
}

void sam_header(FILE *out, const Ref *ref)
{
    int i;

    if (!out)
        return;
    fprintf(out, "@HD\tVN:1.6\tSO:unsorted\n");
    if (ref) {
        for (i = 0; i < ref->n; i++)
            fprintf(out, "@SQ\tSN:%s\tLN:%zu\n",
                    ref->name[i], strlen(ref->seq[i]));
    }
    fprintf(out, "@PG\tID:minialign\tPN:mini-align\n");
}

void sam_record(FILE *out, const Ref *ref, const Read *r, const AlignResult *a)
{
    const char *seq = r->seq;
    const char *qual = r->qual;
    char *rc_seq = NULL, *rc_qual = NULL;
    int L, i;

    if (!out || !r || !a)
        return;

    L = (int)strlen(r->seq);

    /* ---------- 未比对 ---------- */
    if (a->contig < 0 || !ref || a->contig >= ref->n) {
        fprintf(out, "%s\t%d\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n",
                r->id, FLAG_UNMAPPED, r->seq, r->qual);
        return;
    }

    /* ---------- 反向链：SEQ/QUAL 都要按参考正向输出 ---------- */
    if (a->strand) {
        rc_seq = malloc((size_t)L + 1);
        rc_qual = malloc((size_t)L + 1);
        if (!rc_seq || !rc_qual) {
            fprintf(stderr, "[sam] 内存不足，%s 按未比对输出\n", r->id);
            free(rc_seq);
            free(rc_qual);
            fprintf(out, "%s\t%d\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n",
                    r->id, FLAG_UNMAPPED, r->seq, r->qual);
            return;
        }
        revcomp(r->seq, L, rc_seq);
        for (i = 0; i < L; i++)
            rc_qual[i] = r->qual[L - 1 - i];   /* 质量串跟着倒序 */
        rc_qual[L] = '\0';
        seq = rc_seq;
        qual = rc_qual;
    }

    /* ---------- 已比对的记录行：11 必选字段 + NM 标签 ---------- */
    fprintf(out, "%s\t%d\t%s\t%d\t%d\t%dM\t*\t0\t0\t%s\t%s\tNM:i:%d\n",
            r->id,
            a->strand ? FLAG_REVERSE : 0,
            ref->name[a->contig],
            a->pos + 1,                        /* SAM 的 POS 是 1-based */
            a->multi ? MAPQ_MULTI : MAPQ_UNIQUE,
            L,
            seq,
            qual,
            a->mism);

    free(rc_seq);
    free(rc_qual);
}
