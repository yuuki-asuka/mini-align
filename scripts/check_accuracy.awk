# check_accuracy.awk —— 比对准确率核对器（学生自测 / 教师验收共用）
# 用法: awk -f check_accuracy.awk truth.tsv out.sam [-v tol=2]
#   truth.tsv: read_id \t contig \t pos(1-based) \t strand —— gen_data.sh 真值表
#   out.sam:   比对器输出（每行 ≥11 个 Tab 字段，@ 头部行自动跳过）
# 判定: 该 read 已比对(FLAG 不含 4) 且 RNAME==真值contig 且 |POS-真值pos|<=tol
# 输出: 统计表 + 最后一行机器可读 RESULT 行
FILENAME ~ /truth\.tsv$/ {
  if ($0 ~ /^#/) next
  T[$1] = $2 SUBSEP $3 SUBSEP $4
  tot++
  if ($4 == "+") ts++ ; else tm++
  next
}
FILENAME ~ /out\.sam$/ {
  if ($0 ~ /^@/) { nhdr++; next }
  if (NF < 11) { badfmt++; next }
  nrec++
  if (!( $1 in T )) { unknown++; next }
  split(T[$1], f, SUBSEP)
  if (int($2 / 4) % 2 == 1) { unmapped++; next }        # FLAG 含 4 → 未比对
  aligned++
  if ($3 == f[1] && $4 >= f[2] - tol && $4 <= f[2] + tol) {
    matched++
    if (f[3] == "+") mok++ ; else mokm++
  }
  next
}
END {
  tol = (tol == "") ? 2 : tol + 0
  printf "total_reads   %d\n", tot
  printf "sam_records   %d   (header_lines %d, bad_format %d, unknown_reads %d)\n", nrec, nhdr+0, badfmt+0, unknown+0
  printf "aligned       %d   (unmapped %d)\n", aligned+0, unmapped+0
  printf "matched       %d   (tol=%d)\n", matched+0, tol
  printf "accuracy      %.2f%%\n", tot ? matched * 100.0 / tot : 0
  if (ts) printf "strand_plus   %.1f%% (%d/%d)\n", mok * 100.0 / ts, mok+0, ts
  if (tm) printf "strand_minus  %.1f%% (%d/%d)\n", mokm * 100.0 / tm, mokm+0, tm
  printf "RESULT total=%d aligned=%d matched=%d accuracy=%.2f\n", tot, aligned+0, matched+0, tot ? matched * 100.0 / tot : 0
}
