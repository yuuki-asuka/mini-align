/* align.c —— 种子投票比对（对应需求 F2 精确比对 + F3 容错校验）
 *
 * 第一版只做正向链，先确保 F2（索引+种子投票+SAM）达标；
 * 反向互补（F4）与失败兜底留到下一版。
 *
 * 算法（答辩要点）：
 *   1) 种子采样：把 read 均分成 SEEDS_PER_READ 段，每段取一个 KMER_K=15 的种子，
 *      第 i 个种子的起点 = i * (L-K) / (S-1)，首尾对齐，覆盖整条 read。
 *      为什么多个种子：错误率 5% 时一个 15-mer 完全无错的概率只有 0.95^15 ≈ 46%，
 *      单种子方案会有一半以上 read 直接失败；8 个种子时"至少一个干净"的概率
 *      1 - 0.54^8 ≈ 99.3%。
 *   2) 投票：种子查索引得到命中位置 pos，减去该种子在 read 内的偏移 off，
 *      反推候选起点 start = pos - off；同一个 start 被几个种子命中就记几票。
 *      带错误的种子在精确索引里查不到（不会乱投票），干净的种子把票
 *      投给真实位置 —— 这正是多种子能容错的原因。
 *   3) 全长校验：票数最高的若干候选逐碱基比对整条 read，统计错配数；
 *      错配数 <= L * MAX_MISMATCH_PCT / 100 才算命中（F3 容错），
 *      超阈值立即返回。真位置通常错配 ~5%，随机位置几乎不可能通过，
 *      所以校验是最终裁判，也顺带给出 NM:i: 的错配数。
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>

#include "align.h"

#define MAX_CAND     2048   /* 候选位置上限：重复序列会让候选数暴涨，兜个底 */
#define MAX_VERIFY     16   /* 每轮最多做全长校验的候选个数（按票数从高到低） */
#define STACK_CLEN      8   /* contig 长度表放栈上的条数上限 */

typedef struct {
    int contig;
    int pos;
    int votes;
} Cand;

/* (contig,pos) -> 候选下标 的临时哈希表，避免 O(n^2) 线性查找 */
typedef struct {
    uint64_t *key;     /* (contig<<32)|pos 的散列键，CANDMAP_EMPTY 为空 */
    int      *idx;     /* 对应 cand[] 的下标 */
    uint32_t  mask;
} CandMap;

#define CANDMAP_EMPTY UINT64_MAX

static uint32_t mix64(uint64_t x, uint32_t mask)
{
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return (uint32_t)x & mask;
}

static int candmap_init(CandMap *m, size_t cap)
{
    size_t c = 1024, i;

    while (c < cap * 2)
        c <<= 1;
    m->key = malloc(c * sizeof *m->key);
    m->idx = malloc(c * sizeof *m->idx);
    if (!m->key || !m->idx) {
        free(m->key);
        free(m->idx);
        m->key = NULL;
        m->idx = NULL;
        return -1;
    }
    m->mask = (uint32_t)(c - 1);
    for (i = 0; i < c; i++)
        m->key[i] = CANDMAP_EMPTY;
    return 0;
}

static void candmap_free(CandMap *m)
{
    free(m->key);
    free(m->idx);
    m->key = NULL;
    m->idx = NULL;
}

/* 给 (contig,pos) 记一票：已存在则票数 +1，否则新建候选 */
static void vote(CandMap *m, Cand *cand, int *ncand, int contig, int pos)
{
    uint64_t k = ((uint64_t)(uint32_t)contig << 32) | (uint32_t)pos;
    uint32_t i = mix64(k, m->mask);

    for (;;) {
        if (m->key[i] == CANDMAP_EMPTY) {
            if (*ncand >= MAX_CAND)
                return;                     /* 候选太多，放弃新增（正常数据碰不到） */
            m->key[i] = k;
            m->idx[i] = *ncand;
            cand[*ncand].contig = contig;
            cand[*ncand].pos = pos;
            cand[*ncand].votes = 1;
            (*ncand)++;
            return;
        }
        if (m->key[i] == k) {
            cand[m->idx[i]].votes++;
            return;
        }
        i = (i + 1) & m->mask;
    }
}

/* 一轮投票：nseeds 个种子均分整条 read，逐个查索引并计票 */
static void vote_pass(const Ref *ref, const int *clen, const KmerIndex *ix,
                      const char *seq, int L, int nseeds,
                      CandMap *map, Cand *cand, int *ncand)
{
    int span = L - KMER_K, s;

    for (s = 0; s < nseeds; s++) {
        int off = (nseeds == 1) ? 0
                               : (int)((long)s * span / (nseeds - 1));
        const HitList *hl = index_query(ix, seq + off);
        int j;

        if (!hl || hl->n == 0)
            continue;
        for (j = 0; j < hl->n; j++) {
            int c = hl->v[j].contig;
            int start = hl->v[j].pos - off;     /* 反推 read 在参考上的起点 */

            if (c < 0 || c >= ref->n)
                continue;
            if (start < 0)
                continue;                       /* 越出 contig 左端 */
            if (start + L > clen[c])
                continue;                       /* 越出 contig 右端 */
            vote(map, cand, ncand, c, start);
        }
    }
}

/* 全长逐碱基校验：返回错配数；超过阈值返回 -1（提前退出，省无谓比较） */
static int verify_full(const char *refs, const char *rd, int L)
{
    int limit = (int)((long)L * MAX_MISMATCH_PCT / 100);
    int mism = 0, i;

    for (i = 0; i < L; i++) {
        if (refs[i] != rd[i]) {
            if (++mism > limit)
                return -1;
        }
    }
    return mism;
}

/* 选出票数最高、且本轮还没校验过的至多 k 个候选 */
static int pick_top(const Cand *cand, const char *used, int n, int k, int *out)
{
    int sel = 0, i, j;

    if (k > n)
        k = n;
    for (i = 0; i < k; i++) {
        int best = -1;
        for (j = 0; j < n; j++) {
            if (used[j])
                continue;
            if (best < 0 || cand[j].votes > cand[best].votes)
                best = j;
        }
        if (best < 0 || cand[best].votes <= 0)
            break;
        out[sel++] = best;
    }
    return sel;
}

/* 正向比对完整流程 */
static AlignResult search_forward(const Ref *ref, const int *clen, const KmerIndex *ix,
                                  const char *seq, int L)
{
    AlignResult a = { -1, 0, 0, 0, 0 };
    Cand cand[MAX_CAND];
    char used[MAX_CAND];
    CandMap map;
    int ncand = 0;
    int top[MAX_VERIFY], ntop, i;
    int best = -1, bestm = INT_MAX, nmulti = 0;

    if (L < KMER_K)
        return a;                           /* 比 k 还短，给不出种子 */

    if (candmap_init(&map, 64) < 0) {
        fprintf(stderr, "[align] 内存不足\n");
        return a;
    }
    memset(used, 0, sizeof used);

    vote_pass(ref, clen, ix, seq, L, SEEDS_PER_READ, &map, cand, &ncand);
    if (ncand > 0) {
        ntop = pick_top(cand, used, ncand, MAX_VERIFY, top);
        for (i = 0; i < ntop; i++) {
            const Cand *cd = &cand[top[i]];
            int mism;

            used[top[i]] = 1;
            mism = verify_full(ref->seq[cd->contig] + cd->pos, seq, L);
            if (mism < 0)
                continue;                   /* 错配超阈值：不是这里 */
            if (mism < bestm) {
                bestm = mism;
                best = top[i];
                nmulti = 1;
            } else if (mism == bestm) {
                nmulti++;                   /* 另一个位置同样好 → 多命中 */
            }
        }
    }
    candmap_free(&map);

    if (best < 0)
        return a;

    a.contig = cand[best].contig;
    a.pos = cand[best].pos;
    a.strand = 0;
    a.mism = bestm;
    a.multi = (nmulti > 1) ? 1 : 0;
    return a;
}

AlignResult align_read(const Ref *ref, const KmerIndex *ix, const Read *r)
{
    AlignResult a = { -1, 0, 0, 0, 0 };
    int stack_clen[STACK_CLEN];
    int *clen = stack_clen;
    int L, c;

    if (!ref || !ix || !r || !r->seq)
        return a;
    if (ref->n <= 0)
        return a;

    L = (int)strlen(r->seq);

    /* contig 长度表：候选越界检查要用。放栈上，避免全局状态影响多线程复用 */
    if (ref->n > STACK_CLEN) {
        clen = malloc((size_t)ref->n * sizeof *clen);
        if (!clen)
            return a;
    }
    for (c = 0; c < ref->n; c++)
        clen[c] = (int)strlen(ref->seq[c]);

    a = search_forward(ref, clen, ix, r->seq, L);

    if (clen != stack_clen)
        free(clen);
    return a;
}
