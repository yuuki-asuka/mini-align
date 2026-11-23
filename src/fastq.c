/* fastq.c —— FASTQ 测序 reads 解析（对应需求 F1，15 分的一半）
 *
 * 需求要点：
 *   1) 四行一组：@名称 / 序列 / '+' / 质量串（同一条 read 内）
 *   2) 序列与质量串必须等长，不等长视为格式错误返回 -1
 *   3) reads 文件可能很大（压测 1000 条 x 2000bp），必须流式逐条读，
 *      不能整份读进内存
 *
 * 实现策略：main.c 里复用同一个 Read 对象逐条读，所以 seq/qual
 *   用 realloc 按需扩容后反复利用（r->cap 记录容量），全程只有
 *   一次分配；同时兼容"序列/质量被折成多行"的合法 FASTQ。
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

#include "align.h"
#include "io_util.h"

int fastq_next(FILE *fp, Read *r)
{
    StrBuf line = {0}, sq = {0}, qu = {0};
    int rc = -1, st;

    /* ---------- 第 1 行：@名称 ---------- */
    st = read_line(fp, &line);
    if (st == 0) {                       /* 干净的文件结尾 */
        rc = 0;
        goto done;
    }
    if (st < 0)
        goto oom;
    if (line.len == 0 || line.s[0] != '@') {
        fprintf(stderr, "[fastq] 期望以 '@' 开头的名称行，实际是：%.40s\n", line.s);
        goto done;
    }
    {   /* 名称取 '@' 后第一个字段，超长截断到 id[256] 能放下的长度 */
        const char *p = line.s + 1;
        size_t k = 0;
        while (p[k] && !isspace((unsigned char)p[k]) && k < sizeof r->id - 1)
            k++;
        memcpy(r->id, p, k);
        r->id[k] = '\0';
    }
    if (r->id[0] == '\0') {
        fprintf(stderr, "[fastq] 名称行为空\n");
        goto done;
    }

    /* ---------- 第 2 行起：序列，直到遇到 '+' 行 ---------- */
    sq.len = 0;
    if (sq.s)
        sq.s[0] = '\0';
    for (;;) {
        st = read_line(fp, &line);
        if (st <= 0) {
            fprintf(stderr, "[fastq] %s: 缺少 '+' 行，文件可能被截断\n", r->id);
            goto done;
        }
        if (line.len > 0 && line.s[0] == '+')
            break;
        if (sb_push(&sq, line.s, line.len) < 0)
            goto oom;
    }

    /* ---------- 质量串：补到与序列等长为止 ---------- */
    qu.len = 0;
    if (qu.s)
        qu.s[0] = '\0';
    while (qu.len < sq.len) {
        st = read_line(fp, &line);
        if (st <= 0) {
            fprintf(stderr, "[fastq] %s: 质量串不足（序列 %zu，质量 %zu）\n",
                    r->id, sq.len, qu.len);
            goto done;
        }
        if (sb_push(&qu, line.s, line.len) < 0)
            goto oom;
    }
    if (qu.len != sq.len) {
        fprintf(stderr, "[fastq] %s: 序列 %zu 与质量串 %zu 长度不等\n",
                r->id, sq.len, qu.len);
        goto done;
    }

    /* ---------- 拷入 Read（复用已有内存） ---------- */
    {
        int need = (int)sq.len + 1;
        int i;

        if (r->cap < need) {
            int ncap = r->cap > 0 ? r->cap : 4096;
            char *s, *q;
            while (ncap < need)
                ncap *= 2;
            s = realloc(r->seq, (size_t)ncap);
            if (!s)
                goto oom;
            r->seq = s;
            q = realloc(r->qual, (size_t)ncap);
            if (!q)
                goto oom;
            r->qual = q;
            r->cap = ncap;          /* 两个缓冲都成功后才更新容量 */
        }
        memcpy(r->seq, sq.s ? sq.s : "", sq.len + 1);
        memcpy(r->qual, qu.s ? qu.s : "", qu.len + 1);

        /* 统一转大写：部分工具会输出小写碱基，比对时大小写必须一致 */
        for (i = 0; i < (int)sq.len; i++)
            r->seq[i] = (char)toupper((unsigned char)r->seq[i]);
    }
    rc = 1;
    goto done;

oom:
    fprintf(stderr, "[fastq] 内存不足\n");

done:
    sb_free(&line);
    sb_free(&sq);
    sb_free(&qu);
    return rc;
}

void fastq_free(Read *r)   /* 已给实现：seq/qual 由 fastq_next 管理 */
{
    free(r->seq);
    free(r->qual);
    r->seq = r->qual = NULL;
    r->cap = 0;
}
