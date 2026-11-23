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
 *
 * 分层：sam_format() 只负责"一条记录 -> 内存文本"，sam_record() 是写 FILE* 的
 *   薄封装。并行路径下每个线程用 sam_format 产出到自己的缓冲，由主线程按序落盘，
 *   这样既没有输出锁，也不会让记录交错。
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>

#include "align.h"
#include "sam_fmt.h"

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

/* 保证 b 还能再放 need 字节；0 成功 -1 失败 */
static int buf_grow(SamBuf *b, size_t need)
{
    size_t cap;
    char *p;

    if (b->cap - b->len >= need)
        return 0;
    cap = b->cap ? b->cap : 4096;
    while (cap - b->len < need)
        cap *= 2;
    p = realloc(b->s, cap);
    if (!p)
        return -1;
    b->s = p;
    b->cap = cap;
    return 0;
}

/* 把格式化结果追加到 b */
static void buf_printf(SamBuf *b, const char *fmt, ...)
{
    va_list ap;
    int n;

    if (buf_grow(b, 512) < 0)
        return;
    for (;;) {
        va_start(ap, fmt);
        n = vsnprintf(b->s + b->len, b->cap - b->len, fmt, ap);
        va_end(ap);
        if (n < 0)
            return;
        if ((size_t)n < b->cap - b->len) {   /* 放得下 */
            b->len += (size_t)n;
            return;
        }
        if (buf_grow(b, (size_t)n + 1) < 0)  /* 放不下：按实际长度再扩一次 */
            return;
    }
}

void sambuf_free(SamBuf *b)
{
    free(b->s);
    b->s = NULL;
    b->len = b->cap = 0;
}

void sam_format(SamBuf *b, const Ref *ref, const Read *r, const AlignResult *a)
{
    const char *seq, *qual;
    char *rc_buf = NULL;
    int L;

    if (!b || !ref || !r || !a)
        return;

    L = (int)strlen(r->seq);

    /* ---------- 未比对 ---------- */
    if (a->contig < 0 || a->contig >= ref->n) {
        buf_printf(b, "%s\t%d\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n",
                   r->id, FLAG_UNMAPPED, r->seq, r->qual);
        return;
    }

    seq = r->seq;
    qual = r->qual;

    /* ---------- 反向链：SEQ/QUAL 都要按参考正向输出 ---------- */
    if (a->strand) {
        rc_buf = malloc(2 * ((size_t)L + 1));
        if (!rc_buf) {
            /* 内存不足时退化成未比对记录，至少保证 SAM 结构仍然合法 */
            buf_printf(b, "%s\t%d\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n",
                       r->id, FLAG_UNMAPPED, r->seq, r->qual);
            return;
        }
        revcomp(r->seq, L, rc_buf);
        {
            char *q = rc_buf + L + 1;
            int i;
            for (i = 0; i < L; i++)
                q[i] = r->qual[L - 1 - i];      /* 质量串跟着倒序 */
            q[L] = '\0';
            seq = rc_buf;
            qual = q;
        }
    }

    /* ---------- 已比对的记录行：11 必选字段 + NM 标签 ---------- */
    buf_printf(b, "%s\t%d\t%s\t%d\t%d\t%dM\t*\t0\t0\t%s\t%s\tNM:i:%d\n",
               r->id,
               a->strand ? FLAG_REVERSE : 0,
               ref->name[a->contig],
               a->pos + 1,                      /* SAM 的 POS 是 1-based */
               a->multi ? MAPQ_MULTI : MAPQ_UNIQUE,
               L,
               seq,
               qual,
               a->mism);

    free(rc_buf);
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
    /* 线程局部复用缓冲：顺序路径下不重复 malloc */
    static __thread SamBuf sb;

    if (!out)
        return;
    sb.len = 0;
    sam_format(&sb, ref, r, a);
    if (sb.s && sb.len)
        fwrite(sb.s, 1, sb.len, out);
}
