/* align.h —— mini-align 接口约定（骨架已给，不要改动接口）
 * 模块与需求对照：fasta/fastq=F1  index/align=F2 F3 F4  sam=F2 输出
 */
#ifndef ALIGN_H
#define ALIGN_H

#include <stdio.h>

/* ---------- 常量（可调参数，答辩时会被问"为什么是这个值"） ---------- */
#define KMER_K          15   /* k-mer 长度（F2） */
#define SEEDS_PER_READ   8   /* 每条 read 均分取的种子数（F2 建议 8~10） */
#define MAX_MISMATCH_PCT 10  /* 全长校验允许的最大错配百分比（F3） */
#define FLAG_UNMAPPED    4
#define FLAG_REVERSE    16
#define MAPQ_UNIQUE     60
#define MAPQ_MULTI      20

/* ---------- FASTA（F1） ---------- */
typedef struct {
    char **name;   /* contig 名（不含 '>'） */
    char **seq;    /* contig 序列（拼接为一条字符串） */
    int    n;      /* contig 条数 */
} Ref;

int  fasta_load(const char *path, Ref *ref);  /* 成功返回 contig 数，失败 -1 */
void fasta_free(Ref *ref);

/* ---------- FASTQ（F1） ---------- */
typedef struct {
    char  id[256];  /* read 名（不含 '@'） */
    char *seq;      /* 序列（fastq_next 内按需增长） */
    char *qual;     /* 质量串（与 seq 等长） */
    int   cap;      /* 内部容量 */
} Read;

/* 读下一条 read：1=成功 0=EOF -1=格式错误（校验 seq 与 qual 等长） */
int  fastq_next(FILE *fp, Read *r);
void fastq_free(Read *r);

/* ---------- k-mer 索引（F2） ---------- */
typedef struct { int contig; int pos; } Hit;      /* pos 为 0-based */
typedef struct { Hit *v; int n, cap; } HitList;

typedef struct KmerIndex KmerIndex;               /* 实现细节由 index.c 决定 */

KmerIndex *index_build(const Ref *ref);           /* 建索引，失败返回 NULL */
/* 查询 k-mer 的命中位置列表；无命中返回 NULL（调用方负责 index_query_free） */
HitList   *index_query(const KmerIndex *ix, const char *kmer);
void       index_free(KmerIndex *ix);

/* ---------- 比对（F2 精确 / F3 容错 / F4 反向） ---------- */
typedef struct {
    int contig;   /* contig 下标，-1 = 未比对 */
    int pos;      /* 参考左端位置（0-based） */
    int strand;   /* 0 = 正向，1 = 反向 */
    int mism;     /* 全长校验错配数（写 SAM 的 NM:i: 标签） */
    int multi;    /* 票数并列候选数 >1 时置 1（写 MAPQ=20） */
} AlignResult;

AlignResult align_read(const Ref *ref, const KmerIndex *ix, const Read *r);

/* ---------- SAM 输出（F2） ---------- */
void sam_header(FILE *out, const Ref *ref);
void sam_record(FILE *out, const Ref *ref, const Read *r, const AlignResult *a);

#endif /* ALIGN_H */
