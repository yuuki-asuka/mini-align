/* fasta.c —— FASTA 参考基因组解析（对应需求 F1，15 分的一半）
 *
 * 需求要点：
 *   1) '>' 开头为描述行，取第一个字段作为 contig 名
 *   2) 序列行可任意长度换行（gen_data.sh 用 fold -w 60 折过行）
 *   3) 参考基因组可能有多条 contig
 *
 * 实现策略：FASTA 体量不大（默认 2 x 50kb），整份载入内存；
 *   每条 contig 的序列去掉换行后连续存放，后续建 k-mer 索引时
 *   可以按位置直接取 15 个连续碱基，不必再处理跨行。
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

#include "align.h"
#include "io_util.h"

/* 把当前累积的序列提交为一条 contig（接管 name 的所有权）
 * 返回 0 成功，-1 内存不足 */
static int append_contig(Ref *ref, int *n, int *cap,
                         char *name, const StrBuf *seq)
{
    if (*n >= *cap) {
        int ncap = *cap ? *cap * 2 : 4;
        char **nn = realloc(ref->name, (size_t)ncap * sizeof *nn);
        if (!nn)
            return -1;
        ref->name = nn;          /* 两个数组分别扩容：一个失败时另一个仍可用 */
        char **ns = realloc(ref->seq, (size_t)ncap * sizeof *ns);
        if (!ns)
            return -1;
        ref->seq = ns;
        *cap = ncap;
    }

    char *s = malloc(seq->len + 1);
    if (!s)
        return -1;
    if (seq->len)
        memcpy(s, seq->s, seq->len);
    s[seq->len] = '\0';

    ref->name[*n] = name;        /* 接管所有权 */
    ref->seq[*n] = s;
    (*n)++;
    return 0;
}

/* 从 '>' 行里取出 contig 名：跳过前导空白，取到第一个空白为止 */
static char *parse_name(const char *desc)
{
    const char *p = desc;
    size_t k;

    while (*p == ' ' || *p == '\t')
        p++;
    k = 0;
    while (p[k] && !isspace((unsigned char)p[k]))
        k++;
    if (k == 0)
        return NULL;

    char *name = malloc(k + 1);
    if (!name)
        return NULL;
    memcpy(name, p, k);
    name[k] = '\0';
    return name;
}

int fasta_load(const char *path, Ref *ref)
{
    FILE *fp = NULL;
    StrBuf line = {0}, seq = {0};
    char *curname = NULL;
    int cap = 0, n = 0, rc = -1;

    ref->name = NULL;
    ref->seq = NULL;
    ref->n = 0;

    fp = fopen(path, "rb");   /* 二进制打开：换行统一交给 read_line 处理 */
    if (!fp) {
        perror(path);
        return -1;
    }

    for (;;) {
        int st = read_line(fp, &line);

        if (st < 0) {
            fprintf(stderr, "[fasta] 内存不足\n");
            goto done;
        }
        if (st == 0)
            break;                                  /* EOF */

        if (line.len > 0 && line.s[0] == '>') {
            /* ---- 新 contig 开始：先把上一条收尾 ---- */
            if (curname) {
                if (append_contig(ref, &n, &cap, curname, &seq) < 0) {
                    fprintf(stderr, "[fasta] 内存不足\n");
                    goto done;
                }
                curname = NULL;
            }
            curname = parse_name(line.s + 1);
            if (!curname) {
                fprintf(stderr, "[fasta] 第 %d 条 contig 的描述行缺少名称\n", n + 1);
                goto done;
            }
            seq.len = 0;                            /* 序列缓冲复用，从头累积 */
            if (seq.s)
                seq.s[0] = '\0';
        } else {
            /* ---- 序列行：转大写、丢空白后拼接 ---- */
            size_t i;
            if (!curname) {
                if (line.len == 0)
                    continue;                       /* 文件开头的空行 */
                fprintf(stderr, "[fasta] 序列行出现在 '>' 之前（%s）\n", path);
                goto done;
            }
            for (i = 0; i < line.len; i++) {
                char ch = (char)toupper((unsigned char)line.s[i]);
                if (isspace((unsigned char)ch))
                    continue;
                if (sb_push(&seq, &ch, 1) < 0) {
                    fprintf(stderr, "[fasta] 内存不足\n");
                    goto done;
                }
            }
        }
    }

    /* 文件结尾：收尾最后一条 contig */
    if (curname) {
        if (append_contig(ref, &n, &cap, curname, &seq) < 0) {
            free(curname);
            fprintf(stderr, "[fasta] 内存不足\n");
            goto done;
        }
        curname = NULL;
    }
    if (n == 0) {
        fprintf(stderr, "[fasta] %s 中没有任何 contig\n", path);
        goto done;
    }

    ref->n = n;
    rc = n;

done:
    free(curname);
    sb_free(&line);
    sb_free(&seq);
    fclose(fp);
    if (rc < 0) {
        /* 失败时释放已分配的部分，调用方不会拿到半成品 */
        fasta_free(ref);
    }
    return rc;
}

void fasta_free(Ref *ref)
{
    int i;

    if (!ref)
        return;
    for (i = 0; i < ref->n; i++) {
        free(ref->name[i]);
        free(ref->seq[i]);
    }
    free(ref->name);
    free(ref->seq);
    ref->name = NULL;
    ref->seq = NULL;
    ref->n = 0;
}
