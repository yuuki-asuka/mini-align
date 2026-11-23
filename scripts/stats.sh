#!/bin/bash
# stats.sh —— SAM 比对结果统计（对应需求 F5，10 分）
#
# 用法: bash scripts/stats.sh <out.sam>
#
# 输出（KEY VALUE 形式，方便 grep 或再加工）:
#   total_reads 200          SAM 里的 read 总数
#   aligned     200          比对数（FLAG 不含 4）
#   unmapped    0            未比对数
#   rate        100.00       比对率，两位小数（值本身不含百分号）
#   per_contig  chr1 110     每条 contig 的比对条数，一行一条
#
# 说明：这就是 Shell 编程的落地——统计全是文本处理：
#   grep 丢掉 @ 头部、awk 解析 FLAG 的 4 位并按 contig 聚合、sort 排序。
#   一行 C 都不用写，也正好避开"大文件整份读进内存"。
set -uo pipefail

SAM=${1:-}
if [ -z "$SAM" ]; then
    echo "用法: bash scripts/stats.sh <out.sam>" >&2
    exit 1
fi
if [ ! -f "$SAM" ]; then
    echo "文件不存在: $SAM" >&2
    exit 1
fi

# 只取记录行（丢掉 @ 头部），顺手去掉 Windows 的 CR，免得 contig 名带上 \r
records=$(grep -v '^@' "$SAM" | tr -d '\r')
total=$(printf '%s\n' "$records" | grep -c '[^[:space:]]' || true)

# FLAG 的 0x4 位表示"未比对"：flag/4 的最低位为 1 即未比对
aligned=$(printf '%s\n' "$records" | awk -F'\t' '
    NF >= 11 { f = $2 + 0; if (int(f / 4) % 2 == 0) n++ }
    END { print n + 0 }')
unmapped=$((total - aligned))

rate=$(printf '%s\n' "$records" | awk -v a="$aligned" -v t="$total" '
    BEGIN { printf "%.2f", (t > 0) ? a * 100.0 / t : 0 }')

printf 'total_reads %d\n' "$total"
printf 'aligned     %d\n' "$aligned"
printf 'unmapped    %d\n' "$unmapped"
printf 'rate        %s\n' "$rate"

# 各 contig 比对条数：awk 聚合 -> sort 按条数降序（同数按名字升序，输出稳定）
printf '%s\n' "$records" | awk -F'\t' '
    NF >= 11 { f = $2 + 0; if (int(f / 4) % 2 == 0) c[$3]++ }
    END { for (k in c) printf "%s %d\n", k, c[k] }' \
  | sort -k2,2nr -k1,1 \
  | awk '{ printf "per_contig  %s %s\n", $1, $2 }'
