#!/bin/bash
# stats.sh —— SAM 统计（F5，10 分）—— TODO：由学生实现
# 用法: bash scripts/stats.sh <out.sam>
# 要求输出（文本即可，grep 能读到）:
#   total_reads <总 reads 数>
#   aligned     <比对数，FLAG 不含 4>
#   rate        <比对率，两位小数>
#   per_contig  <contig 名> <比对条数>（每条一行）
SAM=${1:?用法: bash scripts/stats.sh <out.sam>}
[ -f "$SAM" ] || { echo "文件不存在: $SAM" >&2; exit 1; }
echo "[TODO] stats.sh 未实现 —— 对应需求 F5 统计脚本（10 分）" >&2
exit 1
