#!/bin/bash
# bench.sh —— 加分项跑分：单线程 vs 多线程耗时、加速比、输出一致性
#
# 用法: bash scripts/bench.sh [reads数]
set -uo pipefail
cd "$(dirname "$0")/.."

READS=${1:-2000}
D=data/bench

if [ ! -f "$D/reads.fq" ]; then
    echo "[bench] 生成压测数据：参考 2 x 100kb，$READS 条 x 2000bp（seed 99）"
    REF_LEN=100000 READS="$READS" bash scripts/gen_data.sh "$D" 99 > /dev/null
fi

ms_of() {   # $1=线程数 $2=输出文件 -> 打印毫秒
    local t0 t1
    t0=$(date +%s%N)
    MINIALIGN_THREADS=$1 ./mini-align "$D/ref.fa" "$D/reads.fq" "$2" 2> /dev/null
    t1=$(date +%s%N)
    echo $(( (t1 - t0) / 1000000 ))
}

echo
echo "数据: 参考 2 x 100kb, $READS 条 x 2000bp"
printf '%-8s %12s %10s\n' "线程数" "耗时(ms)" "加速比"
base=0
for t in 1 2 4 8; do
    ms=$(ms_of "$t" "$D/out_t$t.sam")
    [ "$t" = 1 ] && base=$ms
    if [ "$base" -gt 0 ] && [ "$ms" -gt 0 ]; then
        sp=$(awk -v b="$base" -v m="$ms" 'BEGIN { printf "%.2fx", b / m }')
    else
        sp="-"
    fi
    printf '%-8s %12s %10s\n' "$t" "$ms" "$sp"
done

echo
echo "一致性：多线程输出必须与单线程逐字节相同"
for t in 2 4 8; do
    if cmp -s "$D/out_t1.sam" "$D/out_t$t.sam"; then
        echo "  PASS threads=$t 与单线程一致"
    else
        echo "  FAIL threads=$t 与单线程不同"
    fi
done

echo
echo "准确率（单线程输出）："
./mini-align "$D/ref.fa" "$D/reads.fq" "$D/out.sam" 2> /dev/null
awk -f scripts/check_accuracy.awk "$D/truth.tsv" "$D/out.sam" | tail -4

rm -f "$D"/out_t*.sam
