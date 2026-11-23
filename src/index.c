/* index.c —— k-mer 哈希索引（F2，25 分的核心）
 * TODO: 设计提示（答辩会逐行提问的部分）：
 *   1) 对每条 contig 的每个位置取 k-mer（KMER_K=15），哈希到桶，存 (contig, pos)
 *   2) 哈希函数自选：求和取模 / FNV / 4 碱基 2bit 编码——讲清碰撞处理
 *   3) index_query 返回命中列表；struct KmerIndex 的定义写在本文件内
 *   4) 记得 index_free 释放全部内存（valgrind 无泄漏为佳）
 */
#include <stdio.h>
#include <stdlib.h>
#include "align.h"

KmerIndex *index_build(const Ref *ref)
{
    (void)ref;
    fprintf(stderr, "[TODO] index_build(): 未实现 —— 对应需求 F2 k-mer 哈希索引\n");
    return NULL;
}

HitList *index_query(const KmerIndex *ix, const char *kmer)
{
    (void)ix; (void)kmer;
    fprintf(stderr, "[TODO] index_query(): 未实现 —— 输入 k-mer，输出命中位置列表\n");
    return NULL;
}

void index_free(KmerIndex *ix)
{
    (void)ix;
    /* TODO: 释放桶数组与全部命中列表 */
}
