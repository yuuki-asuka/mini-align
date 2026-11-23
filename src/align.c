/* align.c —— 种子投票比对（F2 精确 + F3 容错 + F4 反向互补，共 55 分中的关键）
 * TODO: 实现提示：
 *   1) F2: read 均分 SEEDS_PER_READ 段，每段取一个 k-mer 查索引，
 *      对候选位置计票；得票最高者做全长逐碱基校验
 *   2) F3: 校验允许错配 <= 读长 * MAX_MISMATCH_PCT / 100，错配数写入 a.mism
 *   3) F4: 正向无候选时对反向互补序列重做 1)~2)，命中则 strand=1
 *   4) 多候选票数并列时 a.multi=1（MAPQ 用 20）
 */
#include <stdio.h>
#include <stdlib.h>
#include "align.h"

AlignResult align_read(const Ref *ref, const KmerIndex *ix, const Read *r)
{
    AlignResult a = { -1, 0, 0, 0, 0 };
    (void)ref; (void)ix; (void)r;
    fprintf(stderr, "[TODO] align_read(): 未实现 —— F2 种子投票 + F3 容错 + F4 反向\n");
    return a;
}
