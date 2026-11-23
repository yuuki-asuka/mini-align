/* align.c —— 种子投票比对（F2 精确 + F3 容错 + F4 反向互补）
 *
 * 算法（答辩要点）：
 *   1) 种子采样：把 read 均分成若干段，每段取一个 KMER_K=15 的种子。
 *      第 i 个种子的起点 = i * (L-K) / (nseeds-1)，首尾对齐覆盖整条 read。
 *      为什么要多个种子：错误率 5% 时，一个 15-mer 完全无错的概率只有
 *      0.95^15 ≈ 46%，也就是单种子方案会有一半以上 read 直接失败；
 *      取 8 个种子时"至少一个干净"的概率 1 - 0.54^8 ≈ 99.3%。
 *   2) 投票：种子查索引得到命中位置 pos，减去该种子在 read 内的偏移 off，
 *      反推候选起点 start = pos - off；同一个 start 被几个种子命中就记几票。
 *      带错误的种子在精确索引里查不到（不会乱投票），干净的种子把票
 *      投给真实位置 —— 这正是多种子能容错的原因。
 *   3) 两级种子策略（把 99.5% 做到 100% 的关键）：
 *      第一级 SEEDS_PER_READ=8 个稀疏种子走"快路径"，正常 read 一次就中；
 *      若 8 个种子因错误全灭（概率 0.54^8 ≈ 0.7%，200 条约 1.4 条），
 *      第二级用至多 512 个稠密种子（短 read 时等价于逐位取种子）再投一轮。
 *      稠密种子只在失败 read 上跑，整体耗时几乎不变。
 *   4) 全长校验：票数最高的若干候选逐碱基比对整条 read，统计错配数；
 *      错配数 <= L * MAX_MISMATCH_PCT / 100 才算命中（F3 容错），
 *      超阈值立即返回。真位置通常错配 ~5%，随机位置几乎不可能通过，
 *      所以校验是最终裁判，也顺带给出 NM:i: 的错配数。
 *   5) 反向链：正向两轮都无命中，再用反向互补序列重来一遍，
 *      命中则 strand=1（F4）。正向优先是题目要求的行为。
 *   6) 多命中：有两个以上候选以相同错配数通过校验时 multi=1（MAPQ=20）。
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>

#include "align.h"

#define MAX_CAND        2048   /* 候选位置上限：重复序列会让候选数暴涨，兜个底 */
#define MAX_VERIFY        16   /* 每轮最多做全长校验的候选个数（按票数从高到低） */
#define DENSE_SEEDS_MAX  512   /* 兜底那一轮的种子数上限 */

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

/* 单方向比对：seq 已经是待比对的（正向或反向互补）序列 */
static AlignResult search_strand(const Ref *ref, const int *clen, const KmerIndex *ix,
                                 const char *seq, int L, int strand)
{
    AlignResult a = { -1, 0, 0, 0, 0 };
    Cand cand[MAX_CAND];
    char used[MAX_CAND];
    CandMap map;
    int ncand = 0, span, nseed_dense, pass;
    int best = -1, bestm = INT_MAX, nmulti = 0;

    if (L < KMER_K)
        return a;                           /* 比 k 还短，给不出种子 */
    span = L - KMER_K;

    if (candmap_init(&map, 64) < 0) {
        fprintf(stderr, "[align] 内存不足\n");
        return a;
    }
    memset(used, 0, sizeof used);

    /* 稠密兜底那一轮的种子数：短 read 就是逐位取种子 */
    nseed_dense = span + 1;
    if (nseed_dense > DENSE_SEEDS_MAX)
        nseed_dense = DENSE_SEEDS_MAX;

    for (pass = 0; pass < 2; pass++) {
        int nseeds = (pass == 0) ? SEEDS_PER_READ : nseed_dense;
        int top[MAX_VERIFY], ntop, i;

        if (pass == 1 && nseed_dense <= SEEDS_PER_READ)
            break;                          /* 兜底轮并不比快路径更密，没必要重跑 */

        vote_pass(ref, clen, ix, seq, L, nseeds, &map, cand, &ncand);
        if (ncand == 0)
            continue;

        ntop = pick_top(cand, used, ncand, MAX_VERIFY, top);
        for (i = 0; i < ntop; i++) {
            const Cand *cd = &cand[top[i]];
            int mism;

            used[top[i]] = 1;               /* 本轮校验过就不再重复 */
            mism = verify_full(ref->seq[cd->contig] + cd->pos, seq, L);
            if (mism < 0)
                continue;                   /* 错配超阈值：不是这里 */
            if (mism < bestm) {
                bestm = mism;
                best = top[i];
                nmulti = 1;                 /* 出现更优结果，多命中数重算 */
            } else if (mism == bestm) {
                nmulti++;                   /* 另一个位置同样好 → 多命中 */
            }
        }
        if (best >= 0)
            break;                          /* 快路径已命中，不必再跑稠密轮 */
    }
    candmap_free(&map);

    if (best < 0)
        return a;                           /* 两轮候选全部不合格 → 未比对 */

    a.contig = cand[best].contig;
    a.pos = cand[best].pos;
    a.strand = strand;
    a.mism = bestm;
    a.multi = (nmulti > 1) ? 1 : 0;
    return a;
}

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

/* ---- contig 长度缓存（每线程一份） ----
 * 每条 read 都要用 contig 长度做越界检查。如果每次都 strlen，
 * 1000 条 read 就要重复扫 200MB 内存，既慢又吃共享带宽（多线程时更要命）。
 * 这里按 Ref 指针缓存一次，命中就直接用；缓存是 __thread 的，
 * 多线程各存一份，互不影响。前提：同一个 Ref 在整个运行期有效且不被修改
 * （main 里正是如此：载入后就只读）。 */
static __thread const Ref *cached_ref;
static __thread int       *cached_len;
static __thread int        cached_n;

static const int *ref_lengths(const Ref *ref)
{
    int i;

    if (cached_ref == ref && cached_len && cached_n == ref->n)
        return cached_len;
    if (!cached_len || cached_n < ref->n) {
        int *p = realloc(cached_len, (size_t)ref->n * sizeof *p);
        if (!p)
            return NULL;
        cached_len = p;
    }
    for (i = 0; i < ref->n; i++)
        cached_len[i] = (int)strlen(ref->seq[i]);
    cached_ref = ref;
    cached_n = ref->n;
    return cached_len;
}

AlignResult align_read(const Ref *ref, const KmerIndex *ix, const Read *r)
{
    AlignResult a = { -1, 0, 0, 0, 0 };
    const int *clen;
    char stackbuf[4096];
    char *rcbuf = stackbuf;
    int L;

    if (!ref || !ix || !r || !r->seq)
        return a;
    if (ref->n <= 0)
        return a;

    L = (int)strlen(r->seq);

    clen = ref_lengths(ref);
    if (!clen)
        return a;

    /* ---- F2/F3：正向先试 ---- */
    a = search_strand(ref, clen, ix, r->seq, L, 0);

    /* ---- F4：正向不行再试反向互补 ---- */
    if (a.contig < 0) {
        if (L + 1 > (int)sizeof stackbuf) {
            rcbuf = malloc((size_t)L + 1);
            if (!rcbuf)
                return a;
        }
        revcomp(r->seq, L, rcbuf);
        a = search_strand(ref, clen, ix, rcbuf, L, 1);
        if (rcbuf != stackbuf)
            free(rcbuf);
    }

    return a;
}
