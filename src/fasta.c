/* fasta.c —— FASTA 解析（F1，15 分的一半）
 * TODO: 实现本文件函数。提示：
 *   1) fopen + fgets 逐行；'>' 行取第一个字段（空白前）为 contig 名
 *   2) 序列行去行尾 '\n'（以及 Windows 文件的 '\r'）后拼接
 *   3) 多条 contig 用动态数组（realloc）管理，每条序列连续存储
 */
#include <stdio.h>
#include <stdlib.h>
#include "align.h"

int fasta_load(const char *path, Ref *ref)
{
    (void)path; (void)ref;
    fprintf(stderr, "[TODO] fasta_load(): 未实现 —— 对应需求 F1 数据解析\n");
    return -1;
}

void fasta_free(Ref *ref)
{
    (void)ref;
    /* TODO: 释放 name/seq 数组本身及其中每个字符串，再释放数组 */
}
