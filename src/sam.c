/* sam.c —— SAM 输出（F2 的输出部分）
 * TODO: 实现提示：
 *   1) sam_header: @HD VN:1.6 SO:unsorted；每条 contig 一行 @SQ SN:<名> LN:<长>；
 *      @PG ID:minialign PN:mini-align —— 分隔符一律 '\t'
 *   2) sam_record: 11 字段 Tab 分隔。a->contig<0 时 FLAG=4 RNAME=* POS=0 其余 *；
 *      命中时 FLAG=0/16、CIGAR=<读长>M、MAPQ=60/20、NM:i:<mism>；
 *      FLAG=16 时 SEQ 输出反向互补序列、QUAL 相应倒序
 *   3) 写完用 cat -A out.sam | head 检查分隔符
 */
#include <stdio.h>
#include "align.h"

void sam_header(FILE *out, const Ref *ref)
{
    (void)out; (void)ref;
    fprintf(stderr, "[TODO] sam_header(): 未实现 —— @HD/@SQ/@PG 头部行\n");
}

void sam_record(FILE *out, const Ref *ref, const Read *r, const AlignResult *a)
{
    (void)out; (void)ref; (void)r; (void)a;
    fprintf(stderr, "[TODO] sam_record(): 未实现 —— 11 字段 Tab 分隔\n");
}
