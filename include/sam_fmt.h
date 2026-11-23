/* sam_fmt.h —— SAM 记录的内存格式化（内部接口）
 *
 * 为什么需要它：pthread 并行时每个工作线程要自己产出 SAM 文本，
 * 最后再由主线程按顺序落盘（这样输出顺序与单线程完全一致）。
 * 如果工作线程直接 fprintf 到同一个 FILE*，就会出现交错与竞态。
 * 所以把"一条记录 -> 文本"抽成 sam_format()，写内存；sam_record() 只是
 * 它的薄封装（格式化到线程局部缓冲再 fwrite）。
 */
#ifndef SAM_FMT_H
#define SAM_FMT_H

#include <stddef.h>

#include "align.h"

typedef struct {
    char  *s;
    size_t len;    /* 已写入字节数（不含结尾 '\0'） */
    size_t cap;
} SamBuf;

/* 把一条 SAM 记录追加到 b 末尾；内存不足时跳过该条（不崩溃） */
void sam_format(SamBuf *b, const Ref *ref, const Read *r, const AlignResult *a);

/* 释放缓冲 */
void sambuf_free(SamBuf *b);

#endif /* SAM_FMT_H */
