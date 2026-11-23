/* index.c —— k-mer 哈希索引（对应需求 F2，25 分的核心）
 *
 * 设计（答辩要点）：
 *   1) k-mer 编码：4 种碱基用 2bit 表示（A=00 C=01 G=10 T=11），
 *      KMER_K=15 → 正好 30bit，塞进 uint32_t。比存字符串省 15 字节，
 *      比较也变成一次整数比较。含 N 等简并碱基的窗口直接跳过（不入索引）。
 *   2) 哈希表：开放寻址 + 线性探测。容量取 >= 2 x 位置数 的 2 的幂，
 *      装载因子 <= 0.5，探测链短、缓存友好。
 *      哈希冲突的兜底是"槽位里存完整的 30bit k-mer 再逐位比较"，
 *      所以哈希撞了也不会误判成同一个 k-mer。
 *   3) 同一 k-mer 在参考上出现多次：每个槽位挂一条链表，
 *      链表节点放在一个大 HitNode 数组里（next 存下标），
 *      插入即头插，查询时顺着走一遍。这样插入是 O(1)、无碎片。
 *   4) 内存：10 万位置时表 512K 槽 x (4+4) B = 4MB，节点 12B x 10 万。
 *
 * 关于 index_query 的返回值：align.h 没有提供 index_query_free，
 *   因此命中列表由索引自己持有并复用（每次查询覆盖上一次的结果），
 *   调用方必须在下次查询前用完 —— align.c 的投票循环正是这样用的。
 *   这个缓冲必须是"每线程一份"，否则多线程并行比对时两个线程会互相覆盖
 *   对方的结果；所以用 __thread 线程局部存储，各线程查各自的，互不干扰。
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "align.h"

#define EMPTY_KEY 0xFFFFFFFFu   /* 空槽标记（30bit 编码不会等于这个值） */

typedef struct {
    int32_t contig;   /* contig 下标 */
    int32_t pos;      /* 0-based 起点 */
    int32_t next;     /* 同 k-mer 的下一个命中（node 下标），-1 结束 */
} HitNode;

struct KmerIndex {
    uint32_t *key;      /* 哈希表：槽位里的 k-mer 编码 */
    int32_t  *head;     /* 哈希表：该 k-mer 命中链表头 */
    uint32_t  mask;     /* 容量 - 1，容量是 2 的幂 */
    HitNode  *node;     /* 全部命中节点的连续存储 */
    size_t    nnode;
    size_t    nodecap;
};

/* ---- 查询结果缓冲：线程局部，多线程下各用各的 ---- */
static __thread Hit    *tls_hits;    /* 缓冲本体 */
static __thread size_t  tls_cap;     /* 缓冲容量（按命中数增长） */
static __thread HitList tls_list;    /* 对外返回的结构，v 指向 tls_hits */

/* 把一个 15bp 的 k-mer 编码成 30bit 整数；遇到非 ACGT 返回 -1 */
static int encode_kmer(const char *s, uint32_t *out)
{
    uint32_t v = 0;
    int i;

    for (i = 0; i < KMER_K; i++) {
        uint32_t c;
        switch (s[i]) {
        case 'A': c = 0u; break;
        case 'C': c = 1u; break;
        case 'G': c = 2u; break;
        case 'T': c = 3u; break;
        default:  return -1;      /* N 等简并碱基：该窗口不可用 */
        }
        v = (v << 2) | c;
    }
    *out = v;
    return 0;
}

/* 32bit 整数散列（乘法 + 异或混合，让低位也能参与定位） */
static uint32_t hash_key(uint32_t k, uint32_t mask)
{
    k ^= k >> 16;
    k *= 0x7feb352du;
    k ^= k >> 15;
    k *= 0x846ca68bu;
    k ^= k >> 16;
    return k & mask;
}

/* 命中节点数组扩容（按需翻倍） */
static int node_reserve(KmerIndex *ix, size_t need)
{
    if (ix->nodecap >= need)
        return 0;
    {
        size_t cap = ix->nodecap ? ix->nodecap : 1024;
        HitNode *p;
        while (cap < need)
            cap *= 2;
        p = realloc(ix->node, cap * sizeof *p);
        if (!p)
            return -1;
        ix->node = p;
        ix->nodecap = cap;
    }
    return 0;
}

/* 插入一个 (k-mer, contig, pos)；0 成功 -1 内存不足 */
static int index_insert(KmerIndex *ix, uint32_t k, int contig, int pos)
{
    uint32_t i = hash_key(k, ix->mask);

    /* 线性探测：直到找到空槽或同一个 k-mer */
    for (;;) {
        if (ix->key[i] == EMPTY_KEY) {
            ix->key[i] = k;
            ix->head[i] = -1;
            break;
        }
        if (ix->key[i] == k)
            break;
        i = (i + 1) & ix->mask;
    }

    if (node_reserve(ix, ix->nnode + 1) < 0)
        return -1;

    /* 头插：同一 k-mer 的出现位置连成一条链 */
    ix->node[ix->nnode].contig = contig;
    ix->node[ix->nnode].pos = pos;
    ix->node[ix->nnode].next = ix->head[i];
    ix->head[i] = (int32_t)ix->nnode;
    ix->nnode++;
    return 0;
}

KmerIndex *index_build(const Ref *ref)
{
    KmerIndex *ix;
    size_t total = 0;
    uint32_t cap = 1024;
    int c;

    if (!ref || ref->n <= 0) {
        fprintf(stderr, "[index] 参考基因组为空，无法建索引\n");
        return NULL;
    }

    /* 先统计全部有效 k-mer 窗口数，用来定表容量 */
    for (c = 0; c < ref->n; c++) {
        size_t len = strlen(ref->seq[c]);
        if (len >= (size_t)KMER_K)
            total += len - KMER_K + 1;
    }
    if (total == 0) {
        fprintf(stderr, "[index] 参考序列全部短于 k=%d，无法建索引\n", KMER_K);
        return NULL;
    }

    ix = calloc(1, sizeof *ix);
    if (!ix)
        return NULL;

    /* 容量 >= 2 x 位置数，装载因子 <= 0.5 */
    while ((size_t)cap < total * 2) {
        uint32_t next = cap << 1;
        if (next <= cap) {                  /* 溢出保护 */
            fprintf(stderr, "[index] 参考基因组过大，超出索引容量上限\n");
            free(ix);
            return NULL;
        }
        cap = next;
    }
    ix->mask = cap - 1;

    ix->key = malloc((size_t)cap * sizeof *ix->key);
    ix->head = malloc((size_t)cap * sizeof *ix->head);
    if (!ix->key || !ix->head || node_reserve(ix, total) < 0) {
        fprintf(stderr, "[index] 内存不足（表容量 %u 槽，%zu 个位置）\n", cap, total);
        index_free(ix);
        return NULL;
    }
    memset(ix->key, 0xFF, (size_t)cap * sizeof *ix->key);   /* 全部置为空槽 */

    /* 每条 contig、每个位置都入索引 */
    for (c = 0; c < ref->n; c++) {
        const char *s = ref->seq[c];
        int len = (int)strlen(s);
        int pos;
        for (pos = 0; pos + KMER_K <= len; pos++) {
            uint32_t k;
            if (encode_kmer(s + pos, &k) < 0)
                continue;                   /* 窗口含 N，跳过 */
            if (index_insert(ix, k, c, pos) < 0) {
                fprintf(stderr, "[index] 内存不足\n");
                index_free(ix);
                return NULL;
            }
        }
    }

    fprintf(stderr, "[index] k=%d contig=%d 位置=%zu 表槽=%u 装载=%.2f\n",
            KMER_K, ref->n, ix->nnode, cap,
            cap ? (double)ix->nnode / (double)cap : 0.0);
    return ix;
}

HitList *index_query(const KmerIndex *ix, const char *kmer)
{
    uint32_t k, i;
    int32_t p;
    int n;

    if (!ix || !kmer)
        return NULL;
    if (encode_kmer(kmer, &k) < 0)
        return NULL;                        /* 查询串里含 N，必然查不到 */

    i = hash_key(k, (uint32_t)ix->mask);
    for (;;) {
        if (ix->key[i] == EMPTY_KEY)
            return NULL;                    /* 探测到空槽：索引里没有 */
        if (ix->key[i] == k)
            break;
        i = (i + 1) & (uint32_t)ix->mask;
    }

    /* 命中列表写进本线程的缓冲（接口未提供 free，归属为缓存而非索引） */
    n = 0;
    for (p = ix->head[i]; p >= 0; p = ix->node[p].next)
        n++;                                /* 先数一遍，一次扩够 */

    if ((size_t)n > tls_cap) {
        Hit *v = realloc(tls_hits, (size_t)n * sizeof *v);
        if (!v)
            return NULL;
        tls_hits = v;
        tls_cap = (size_t)n;
    }

    tls_list.n = 0;
    tls_list.cap = (int)tls_cap;
    tls_list.v = tls_hits;
    for (p = ix->head[i]; p >= 0; p = ix->node[p].next) {
        tls_list.v[tls_list.n].contig = ix->node[p].contig;
        tls_list.v[tls_list.n].pos = (int)ix->node[p].pos;
        tls_list.n++;
    }
    return &tls_list;
}

void index_free(KmerIndex *ix)
{
    if (!ix)
        return;
    free(ix->key);
    free(ix->head);
    free(ix->node);
    free(ix);
}
