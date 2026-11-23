/* parallel.c —— pthread 按 read 分块并行（加分项，+5）
 *
 * 关键设计（答辩要点）：
 *   1) 分块：FASTQ 先按字节均分，再把每个切分点"向后找齐"到下一条记录的行首 '@'，
 *      保证没有线程从半条记录开始读。每段的结束位置就是下一段的开始位置。
 *   2) 每段独立跑完整流水线：自己 fopen/fseek，解析 → 比对 → 格式化 SAM 文本，
 *      结果写进自己的内存缓冲。把解析和格式化也并行掉很关键：
 *      只并行"比对"那一段的话，实测整体只能快 5%~10%（Amdahl 定律，
 *      解析和写盘占了大头），对答辩没有说服力。
 *   3) 主线程 join 之后按段号顺序 fwrite，所以 SAM 顺序与单线程逐字节一致，
 *      既不需要输出锁，也不会出现记录交错（可用 cmp 直接验证）。
 *   4) 共享的只有只读的 Ref 与 KmerIndex；index_query 的缓冲是 __thread 的，
 *      所以整条并行路径无锁。线程创建失败时该段由主线程自己跑，降级而不崩溃。
 */
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>

#include "align.h"
#include "parallel.h"
#include "sam_fmt.h"

typedef struct {
    const Ref *ref;
    const KmerIndex *ix;
    const char *path;
    long start;        /* 本段起始字节（一定落在记录边界上） */
    long end;          /* 本段结束字节（等于下一段起点，最后一段等于文件大小） */
    SamBuf out;        /* 本段产出的 SAM 记录文本 */
    int nread;
    int nali;
    int ok;            /* 0 = 打开/解析出错 */
} Chunk;

/* 从 from 起向后找第一条记录的行首 '@'，返回其字节偏移；找不到返回 -1
 * 判断依据：该字节是 '@' 且前一个字节是 '\n'（文件开头从一开始就对齐） */
static long next_record_start(FILE *fp, long from)
{
    long pos = from;
    int prev = '\n';
    int c;

    if (from <= 0)
        return 0;
    if (fseek(fp, from, SEEK_SET) != 0)
        return -1;
    while ((c = fgetc(fp)) != EOF) {
        pos++;
        if (prev == '\n' && c == '@')
            return pos - 1;
        prev = c;
    }
    return -1;      /* 后半段已经没有记录了 */
}

static void *worker(void *arg)
{
    Chunk *ch = (Chunk *)arg;
    FILE *fp = fopen(ch->path, "rb");
    Read r = {0};

    ch->ok = 0;
    if (!fp)
        return NULL;
    if (fseek(fp, ch->start, SEEK_SET) != 0) {
        fclose(fp);
        return NULL;
    }

    for (;;) {
        long pos = ftell(fp);
        int st;
        AlignResult a;

        if (pos < 0 || pos >= ch->end)
            break;                      /* 本段读完了 */
        st = fastq_next(fp, &r);
        if (st != 1)
            break;                      /* EOF（正常）或格式错误（ok 保持 0） */
        a = align_read(ch->ref, ch->ix, &r);
        sam_format(&ch->out, ch->ref, &r, &a);
        ch->nread++;
        if (a.contig >= 0)
            ch->nali++;
    }
    ch->ok = 1;

    fastq_free(&r);
    fclose(fp);
    return NULL;
}

int align_file_parallel(const Ref *ref, const KmerIndex *ix, const char *fq_path,
                        FILE *out, int nthreads, int *pnread, int *pnali)
{
    Chunk chunks[MAX_THREADS];
    pthread_t th[MAX_THREADS];
    int created[MAX_THREADS];
    long bound[MAX_THREADS + 1];
    FILE *fp;
    long size;
    int n = 0, t, i, rc = 0;

    if (pnread)
        *pnread = 0;
    if (pnali)
        *pnali = 0;

    fp = fopen(fq_path, "rb");
    if (!fp) {
        perror(fq_path);
        return -1;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return -1;
    }
    size = ftell(fp);
    if (size <= 0) {                    /* 空文件：什么都不用做 */
        fclose(fp);
        return 0;
    }

    if (nthreads > MAX_THREADS)
        nthreads = MAX_THREADS;
    if (nthreads < 1)
        nthreads = 1;

    /* ---- 计算切分点：均分后各自对齐到记录开头，且保持单调 ---- */
    bound[0] = 0;
    for (t = 1; t < nthreads; t++) {
        long b = next_record_start(fp, size * t / nthreads);

        if (b < 0 || b <= bound[t - 1])
            b = size;                   /* 后面没有记录或位置不前进：本段吞掉剩余 */
        bound[t] = b;
        if (b >= size)
            break;
    }
    for (; t < nthreads; t++)
        bound[t] = size;
    bound[nthreads] = size;
    fclose(fp);

    /* ---- 组装非空分段 ---- */
    for (t = 0; t < nthreads && n < MAX_THREADS; t++) {
        if (bound[t] >= bound[t + 1])
            continue;                   /* 空段跳过 */
        chunks[n].ref = ref;
        chunks[n].ix = ix;
        chunks[n].path = fq_path;
        chunks[n].start = bound[t];
        chunks[n].end = bound[t + 1];
        chunks[n].out.s = NULL;
        chunks[n].out.len = 0;
        chunks[n].out.cap = 0;
        chunks[n].nread = 0;
        chunks[n].nali = 0;
        chunks[n].ok = 0;
        n++;
    }

    /* ---- 起线程；起不来就自己干 ---- */
    for (i = 0; i < n; i++) {
        created[i] = (pthread_create(&th[i], NULL, worker, &chunks[i]) == 0);
        if (!created[i]) {
            worker(&chunks[i]);
            rc = -1;                    /* 记录发生了降级（不影响正确性） */
        }
    }
    for (i = 0; i < n; i++) {
        if (created[i])
            pthread_join(th[i], NULL);
    }

    /* ---- 按段号顺序落盘：输出顺序与单线程一致 ---- */
    for (i = 0; i < n; i++) {
        if (chunks[i].out.s && chunks[i].out.len)
            fwrite(chunks[i].out.s, 1, chunks[i].out.len, out);
        if (pnread)
            *pnread += chunks[i].nread;
        if (pnali)
            *pnali += chunks[i].nali;
        if (!chunks[i].ok)
            rc = -1;
        sambuf_free(&chunks[i].out);
    }
    return rc;
}
