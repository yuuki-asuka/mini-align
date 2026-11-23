#!/bin/bash
# test.sh —— 冒烟测试：数据 → 运行 → SAM 结构 → 准确率
# 骨架阶段显示 TODO 属预期，随模块完成逐步转绿
set -uo pipefail
cd "$(dirname "$0")/.."

pass=0; fail=0; todo=0
ok()  { echo "PASS $1"; pass=$((pass + 1)); }
bad() { echo "FAIL $1"; fail=$((fail + 1)); }
skip() { echo "TODO $1"; todo=$((todo + 1)); }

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
if ./mini-align data/ref.fa data/reads.fq out.sam 2> align.log; then
  ok "比对器运行"
else
  skip "比对器运行（模块未实现？见 align.log 首行：$(grep -m1 '^\[TODO\]' align.log || echo 无输出)）"
fi

# 3) SAM 结构合法性：非 @ 行必须 >= 11 个 Tab 字段
#    注意用 grep . >/dev/null 而非 grep -q：pipefail 下 grep -q 会因 SIGPIPE 误判
if [ -s out.sam ] && grep -v "^@" out.sam | grep . > /dev/null; then
  if awk -F"\t" '!/^@/ && NF < 11 { b++ } END { exit b ? 1 : 0 }' out.sam; then
    ok "SAM 结构（非头行 >= 11 个 Tab 字段）"
  else
    bad "SAM 结构（存在字段数 < 11 的记录行）"
  fi
else
  skip "SAM 结构（无比对记录可查）"
fi

# 4) 准确率核对（F2 >= 90%，F3 >= 95%）
if [ -s out.sam ] && grep -v "^@" out.sam | grep . > /dev/null; then
  awk -f scripts/check_accuracy.awk data/truth.tsv out.sam
else
  skip "准确率核对（无比对记录可查）"
fi

echo
echo "结果: PASS=$pass FAIL=$fail TODO=$todo"
if [ "$fail" -gt 0 ]; then exit 1; fi
