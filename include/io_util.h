/* io_util.h —— fasta.c / fastq.c 共用的行读取与增长缓冲（内部工具头，非对外接口）
 *
 * 为什么单独抽出来：FASTA/FASTQ 都要求"行长度不定、序列行可任意换行"，
 * 固定长度的 fgets 缓冲会截断长行，因此统一用可按需 realloc 的 StrBuf
 * 逐字符读行。放在头文件里用 static inline，避免两个模块各写一份实现，
 * 又不引入额外的编译单元。
 */
#ifndef IO_UTIL_H
#define IO_UTIL_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* 可增长的字符串缓冲（始终以 '\0' 结尾，len 不含结尾符） */
typedef struct {
    char  *s;
    size_t len, cap;
} StrBuf;

/* 保证容量 >= need（含结尾 '\0' 的位置）；0 成功 -1 失败 */
static inline int sb_reserve(StrBuf *b, size_t need)
{
    if (b->cap >= need)
        return 0;
    size_t cap = b->cap ? b->cap : 128;
    while (cap < need)
        cap *= 2;
    char *p = realloc(b->s, cap);
    if (!p)
        return -1;
    b->s = p;
    b->cap = cap;
    return 0;
}

/* 追加 n 个字节；0 成功 -1 失败 */
static inline int sb_push(StrBuf *b, const char *s, size_t n)
{
    if (sb_reserve(b, b->len + n + 1) < 0)
        return -1;
    memcpy(b->s + b->len, s, n);
    b->len += n;
    b->s[b->len] = '\0';
    return 0;
}

static inline void sb_free(StrBuf *b)
{
    free(b->s);
    b->s = NULL;
    b->len = b->cap = 0;
}

/* 读一整行（不含 '\n'，并丢弃行尾 '\r'）
 * 返回 1=读到一行 0=EOF -1=内存不足
 * 注意：用 fgetc 逐字符读，行多长都不会截断；\r 一律丢弃，
 *       因此 Windows 的 CRLF 与 Linux 的 LF 都能正确解析。 */
static inline int read_line(FILE *fp, StrBuf *line)
{
    int c, got = 0;

    line->len = 0;
    if (line->s)
        line->s[0] = '\0';

    while ((c = fgetc(fp)) != EOF) {
        got = 1;
        if (c == '\n')
            break;
        if (c == '\r')
            continue;
        char ch = (char)c;
        if (sb_push(line, &ch, 1) < 0)
            return -1;
    }
    if (!got)
        return 0;
    /* 空行也要保证 s 可用，便于调用方直接当字符串用 */
    if (sb_reserve(line, line->len + 1) < 0)
        return -1;
    line->s[line->len] = '\0';
    return 1;
}

#endif /* IO_UTIL_H */
