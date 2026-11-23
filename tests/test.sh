#!/bin/bash
# test.sh —— 冒烟测试 + 规范测试
#   1) 数据生成（同 seed 可复现）        2) 比对器运行
#   3) SAM 结构合法性                    4) 准确率核对（F2>=90% / F3>=95%）
#   5) SAM 规范细查（头部/FLAG/POS/MAPQ/CIGAR/NM）  6) stats.sh 输出（F5）
#   7) 异常输入必须报错退出非 0           8) 同 seed 数据可复现
set -uo pipefail
cd "$(dirname "$0")/.."

pass=0; fail=0; todo=0
ok()  { echo "PASS $1"; pass=$((pass + 1)); }
bad() { echo "FAIL $1"; fail=$((fail + 1)); }
skip() { echo "TODO $1"; todo=$((todo + 1)); }

TMPD=$(mktemp -d); trap 'rm -rf "$TMPD"' EXIT

# 1) 测试数据（同 seed 可复现）
if [ ! -f data/reads.fq ] || [ ! -f data/truth.tsv ]; then
  bash scripts/gen_data.sh data 42 > /dev/null
fi
if [ -f data/reads.fq ] && [ -f data/truth.tsv ]; then
  ok "测试数据生成"
else
  bad "测试数据生成"
fi

# 2) 运行比对器
have_sam=0
if ./mini-align data/ref.fa data/reads.fq out.sam 2> align.log; then
  ok "比对器运行"
  have_sam=1
else
  bad "比对器运行（见 align.log 末行：$(tail -1 align.log 2>/dev/null)）"
fi

# 3) SAM 结构合法性：非 @ 行必须 >= 11 个 Tab 字段
#    注意用 grep . >/dev/null 而非 grep -q：pipefail 下 grep -q 会因 SIGPIPE 误判
if [ "$have_sam" = 1 ] && grep -v "^@" out.sam | grep . > /dev/null; then
  if awk -F"\t" '!/^@/ && NF < 11 { b++ } END { exit b ? 1 : 0 }' out.sam; then
    ok "SAM 结构（非头行 >= 11 个 Tab 字段）"
  else
    bad "SAM 结构（存在字段数 < 11 的记录行）"
  fi
else
  skip "SAM 结构（无比对记录可查）"
fi

# 4) 准确率核对（F2 >= 90%，F3 >= 95%）
if [ "$have_sam" = 1 ] && grep -v "^@" out.sam | grep . > /dev/null; then
  acc=$(awk -f scripts/check_accuracy.awk data/truth.tsv out.sam | sed -n 's/^RESULT.*accuracy=//p')
  sm=$(awk -f scripts/check_accuracy.awk data/truth.tsv out.sam | sed -n 's/^strand_minus *//p')
  echo "     准确率 $acc%   反向链 $sm"
  if [ "$(echo "$acc" | cut -d. -f1)" -ge 95 ]; then
    ok "准确率 >= 95%（容错达标）"
  else
    bad "准确率 $acc% < 95%"
  fi
  if [ -n "$sm" ] && [ "$(echo "$sm" | cut -d. -f1)" -ge 90 ]; then
    ok "反向链 >= 90%"
  else
    bad "反向链不足（$sm）"
  fi
else
  skip "准确率核对（无比对记录可查）"
fi

# 5) SAM 规范细查：头部三类行、FLAG/POS/MAPQ/CIGAR/NM 取值合法
if [ "$have_sam" = 1 ] && [ -s out.sam ]; then
  bad5=0
  grep -q '^@HD' out.sam || { echo "     缺 @HD 头"; bad5=1; }
  grep -q '^@SQ' out.sam || { echo "     缺 @SQ 头"; bad5=1; }
  grep -q '^@PG' out.sam || { echo "     缺 @PG 头"; bad5=1; }
  awk -F"\t" '
    /^@/ { next }
    {
      if ($2 != 0 && $2 != 4 && $2 != 16) { printf "     FLAG 非法: %s\n", $2; e=1 }
      if ($2 != 4) {
        if ($4 + 0 < 1) { printf "     POS 非正: %s\n", $4; e=1 }
        if ($5 != 60 && $5 != 20) { printf "     MAPQ 非 60/20: %s\n", $5; e=1 }
        if ($6 !~ /^[0-9]+M$/) { printf "     CIGAR 非法: %s\n", $6; e=1 }
        if ($12 !~ /^NM:i:[0-9]+$/) { printf "     NM 标签缺失/非法: %s\n", $12; e=1 }
        if (length($10) != length($11)) { printf "     SEQ/QUAL 不等长: %s\n", $1; e=1 }
      }
    }
    END { exit e ? 1 : 0 }' out.sam || bad5=1
  if [ "$bad5" = 0 ]; then
    ok "SAM 规范（头部/FLAG/POS/MAPQ/CIGAR/NM/SEQ-QUAL）"
  else
    bad "SAM 规范细查未通过"
  fi
else
  skip "SAM 规范细查（无反比记录）"
fi

# 6) stats.sh（F5）
if [ "$have_sam" = 1 ] && [ -s out.sam ]; then
  st=$(bash scripts/stats.sh out.sam 2>&1)
  if [ $? -eq 0 ] && echo "$st" | grep -q "total_reads" \
     && echo "$st" | grep -q "aligned" && echo "$st" | grep -q "rate"; then
    ok "stats.sh 输出 total_reads/aligned/rate"
  else
    bad "stats.sh 输出不完整"
  fi
else
  skip "stats.sh（无 SAM 可统计）"
fi

# 7) 异常输入：空 FASTA 应报错退出；质量串不等长应被检出并报告
#    注意：main.c 是课程骨架、按原样保留，它对 FASTQ 格式错误只打印诊断继续跑（退出码 0），
#    所以我这里断言"错误被检出并报告到 stderr"，而不是退出码。
: > "$TMPD/empty.fa"
if ./mini-align "$TMPD/empty.fa" data/reads.fq "$TMPD/x.sam" > /dev/null 2>&1; then
  bad "空 FASTA 应报错但退出码为 0"
else
  ok "空 FASTA 正确报错"
fi
printf '@r1\nACGTACGT\n+\nIII\n' > "$TMPD/bad.fq"
err=$(./mini-align data/ref.fa "$TMPD/bad.fq" "$TMPD/y.sam" 2>&1 >/dev/null)
if echo "$err" | grep -q '质量串\|不等长\|格式错误'; then
  ok "质量串不等长被检出并报告"
else
  bad "质量串不等长未被检出（stderr: $err）"
fi

# 8) 同 seed 数据可复现
#    注意：必须是"同一次运行里生成两份来比"，而不是拿新生成的和 data/ 里的旧文件比。
#    data/ 可能来自另一台机器（工作区被拷贝过），而 gawk 的 rand() 跨版本/跨平台
#    不保证同一序列（实测 Windows gawk 5.4 与 Linux gawk 5.0.1 生成的参考不同）。
#    只要同一台机器上"同 seed 生成两次逐字节一致"，就满足课程要求的可复现性。
bash scripts/gen_data.sh "$TMPD/r1" 42 > /dev/null 2>&1
bash scripts/gen_data.sh "$TMPD/r2" 42 > /dev/null 2>&1
if cmp -s "$TMPD/r1/ref.fa" "$TMPD/r2/ref.fa" \
   && cmp -s "$TMPD/r1/reads.fq" "$TMPD/r2/reads.fq" \
   && cmp -s "$TMPD/r1/truth.tsv" "$TMPD/r2/truth.tsv"; then
  ok "同 seed 两次生成逐字节一致"
else
  bad "同 seed 两次生成不一致（数据生成不可复现）"
fi

echo
echo "结果: PASS=$pass FAIL=$fail TODO=$todo"
if [ "$fail" -gt 0 ]; then exit 1; fi
