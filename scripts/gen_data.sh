#!/bin/bash
# gen_data.sh —— 三代测序数据模拟器（bash/awk 教学版）
# 用法: bash gen_data.sh <输出目录> [seed]
#   同 seed 两次生成结果完全一致（bash $RANDOM + awk srand，gawk 下确定）
#   环境变量: REF_LEN(参考长度,默认50000) N_CONTIG(默认2) READS(默认200)
#             READ_LEN(默认2000) ERR_PM(错误率,千分比,默认50)
# 产物: ref.fa / reads.fq / truth.tsv (read_id, contig, pos, strand)
set -euo pipefail

OUT=${1:?用法: gen_data.sh <输出目录> [seed]}
SEED=${2:-42}
REF_LEN=${REF_LEN:-50000}
N_CONTIG=${N_CONTIG:-2}
READS=${READS:-200}
READ_LEN=${READ_LEN:-2000}
ERR_PM=${ERR_PM:-50}

case "$OUT" in
  *..*) echo "[安全] 输出目录不允许包含 .." >&2; exit 1 ;;
esac
mkdir -p "$OUT"
: > "$OUT/ref.fa"; : > "$OUT/reads.fq"; : > "$OUT/truth.tsv"   # 重复生成到旧目录时先清空

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# 1) seed 化伪随机 → ACGT 平铺序列（bash $RANDOM：同 seed 序列固定，保证可复现）
declare -a BASES=(A C G T)
RANDOM=$SEED
pool=""
for (( b = 0; b < REF_LEN; b++ )); do
  pool+=${BASES[RANDOM % 4]}
done
printf '%s' "$pool" > "$TMP/pool.flat"

# 2) 平铺序列切成 N_CONTIG 条 contig
SPLIT=$(( REF_LEN / N_CONTIG ))
i=1; pos=0
while [ "$i" -le "$N_CONTIG" ]; do
  if [ "$i" -eq "$N_CONTIG" ]; then
    tail -c "+$((pos + 1))" "$TMP/pool.flat" > "$TMP/contig_$i.txt"
  else
    head -c "$SPLIT" "$TMP/pool.flat" > "$TMP/contig_$i.txt"
  fi
  pos=$(( pos + $(wc -c < "$TMP/contig_$i.txt") ))
  echo >> "$TMP/contig_$i.txt"   # 补换行：保证 fold 输出末行带回车
  i=$(( i + 1 ))
done

# 3) 按 contig 采样 reads（含 10% 反向链 + ERR_PM 千分比替换错误）
sample_contig() { # $1=contig文件 $2=名称 $3=条数 $4=seed $5=fq $6=truth
  local seqf=$1 cname=$2 n=$3 seed=$4 fq=$5 tv=$6
  awk -v seed="$seed" -v n="$n" -v rl="$READ_LEN" -v name="$cname" \
        -v err_pm="$ERR_PM" -v fqf="$fq" -v tvf="$tv" '
      BEGIN {
        srand(seed + 7)
        comp["A"] = "T"; comp["T"] = "A"; comp["C"] = "G"; comp["G"] = "C"
      }
    FNR == 1 { seq = $0 }
    function revcomp(s,  i, o) {
      o = ""
      for (i = length(s); i >= 1; i--) o = o comp[substr(s, i, 1)]
      return o
    }
    END {
      L = length(seq)
      if (L <= rl) { printf "[gen] %s 太短，跳过\n", name > "/dev/stderr"; exit }
      for (i = 1; i <= n; i++) {
        start = int(rand() * (L - rl)) + 1
        raw = substr(seq, start, rl)
        strand = (int(rand() * 10) == 0) ? "-" : "+"
        r = (strand == "-") ? revcomp(raw) : raw
        out = ""; qual = ""
        for (j = 1; j <= length(r); j++) {
          b = substr(r, j, 1)
          if (int(rand() * 1000) < err_pm) {
            others = "ACGT"; gsub(b, "", others)
            b = substr(others, int(rand() * 3) + 1, 1)
            out = out b; qual = qual "5"
          } else { out = out b; qual = qual "I" }
        }
        printf "@read_%s_%04d\n%s\n+\n%s\n", substr(name, 4), i, out, qual >> fqf
        printf "read_%s_%04d\t%s\t%d\t%s\n", substr(name, 4), i, name, start, strand >> tvf
      }
      close(fqf); close(tvf)
    }' "$seqf"
}

# 4) 输出 FASTA + 采样
i=1
: > "$OUT/reads.fq"; : > "$OUT/truth.tsv"
while [ "$i" -le "$N_CONTIG" ]; do
  cname="chr$i"
  n=$(( READS / N_CONTIG ))
  [ "$i" -eq "$N_CONTIG" ] && n=$(( READS - (N_CONTIG - 1) * n ))
  { echo ">$cname simulated contig"; fold -w 60 "$TMP/contig_$i.txt"; } >> "$OUT/ref.fa"
  sample_contig "$TMP/contig_$i.txt" "$cname" "$n" "$(( SEED + i ))" \
                "$OUT/reads.fq" "$OUT/truth.tsv"
  i=$(( i + 1 ))
done

echo "[gen] 参考 $N_CONTIG x ${REF_LEN}bp / reads $READS x ${READ_LEN}bp / 错误率 ${ERR_PM} permille"
echo "[gen] 输出: $OUT (ref.fa reads.fq truth.tsv)"
