#!/usr/bin/env bash
# Stage-timed comparison of mosm on a packet stream against a conventional
# C++ baseline (bench/gold.cpp) on FASTA: plain, gzip and zstd, each both
# wrapped at 60 columns (as distributed) and one line per sequence.
#
# Stages, in seconds, summed over the run:
#   read   mosm: the `rd` label (pull a batch: read, decompress, decode)
#          gold: read + decompress + parse into batches
#   inner  mosm: the `batch` label (the per-batch parallel stage)
#          gold: the same per-sequence work
#   out    mosm: run - read - inner (render, hand to the output stream)
#          gold: render + fwrite
#   pass   mosm: the `run` label; gold: the whole in-process time
#   wall   the whole command, process start to exit
#
# Usage: bench/stages.sh [FASTA]   (default data/gencode.v50.transcripts.fa)
#   MOSM_BENCH_REPS=N   repetitions (default 3)
# Writes bench/stages.tsv and prints medians. Inputs are made once, under
# bench/. Load from other work on the machine inflates every number; the
# load1 column records it. The uncompressed inputs are 1.5 GB each, so their
# read times depend on whether they are still in the page cache.
set -uo pipefail
cd "$(dirname "$0")/.."

FASTA=${1:-data/gencode.v50.transcripts.fa}
REPS=${MOSM_BENCH_REPS:-3}
STEM=bench/$(basename "${FASTA%.*}")
DAT=$STEM.dat
ONE=$STEM.oneline.fa
OUT=bench/stages.tsv
ERR=bench/last.err
PIX=${CONDA_PREFIX:-/env/.pixi/envs/default}

[ -r "$FASTA" ] || { echo "no such FASTA: $FASTA" >&2; exit 1; }
guard() { /work/scripts/memguard -q -m 8192 -t 1200 -- "$@"; }
load1() { cut -d' ' -f1 /proc/loadavg; }

GOLDFLAGS=(-O2 -std=c++20 -Ilib/src -I"$PIX/include" -L"$PIX/lib" -Wl,-rpath,"$PIX/lib")
guard g++ "${GOLDFLAGS[@]}" -o bench/gold bench/gold.cpp -lz -lzstd || exit 1
guard env GHCRTS=-M2g morloc make -o mosm main.loc > /dev/null || exit 1

[ -s "$DAT" ] || guard ./mosm --quiet -f packet -z 3 convert "$FASTA" > "$DAT"
[ -s "$ONE" ] || guard bench/gold filter "$FASTA" > "$ONE" 2> /dev/null
for f in "$FASTA" "$ONE"; do
    b=bench/$(basename "$f")
    [ -s "$b.gz" ] || guard sh -c 'gzip -6 -c "$1" > "$2"' gz "$f" "$b.gz"
    [ -s "$b.zst" ] || guard zstd -q -T1 -3 -c "$f" -o "$b.zst"
done
ls -l "$DAT" bench/*.gz bench/*.zst | awk '{print $5, $NF}' >&2

lab() { awk -F'\t' -v g="$1" '$1=="BENCH" && $2==g {printf "%.3f", $9; f=1} END{if(!f) printf "-"}' "$ERR"; }
gst() { awk -F'\t' -v k="$1" '$1=="GOLD"{for(i=1;i<=NF;i++){split($i,a,"="); if(a[1]==k){printf "%s", a[2]; f=1}}} END{if(!f) printf "-"}' "$ERR"; }
wall() {
    local t0=$EPOCHREALTIME
    if ! guard "$@" > /dev/null 2> "$ERR"; then
        grep -v '^BENCH' "$ERR" | head -n 3 >&2; printf FAIL; return
    fi
    awk -v a="$t0" -v b="$EPOCHREALTIME" 'BEGIN{printf "%.3f", b-a}'
}
row() { (IFS=$'\t'; echo "$*") >> "$OUT"; }

printf 'tool\tinput\tcmd\tthreads\trep\tload1\twall\tread\tinner\tout\tpass\n' > "$OUT"

# name|mosm args|gold args; a '_' in an argument stands for a space
SPECS=(
    "filter-none|filter|filter"
    "filter-length|filter -l 1000 -s 5000|filter -l 1000 -s 5000"
    "filter-comp|filter -c GC_>_.5|filter -c GC_>_0.5"
    "stat|stat|stat"
    "cstat-p|cstat -p|cstat -p"
)
INPUTS=("$FASTA" "bench/$(basename "$FASTA").gz" "bench/$(basename "$FASTA").zst"
        "$ONE" "$ONE.gz" "$ONE.zst")

for rep in $(seq "$REPS"); do
    for spec in "${SPECS[@]}"; do
        IFS='|' read -r name margs gargs <<< "$spec"
        read -r -a ma <<< "$margs"; read -r -a ga <<< "$gargs"
        ma=("${ma[@]//_/ }"); ga=("${ga[@]//_/ }")
        for t in 1 0; do
            l=$(load1); w=$(wall ./mosm "${ma[@]}" -t "$t" "$DAT")
            r=$(lab rd); b=$(lab batch); p=$(lab run)
            o=$(awk -v p="$p" -v r="$r" -v b="$b" 'BEGIN{ if (p=="-"||r=="-"||b=="-") print "-"; else printf "%.3f", p-r-b }')
            row mosm packet-z3 "$name" "$t" "$rep" "$l" "$w" "$r" "$b" "$o" "$p"
        done
        for inp in "${INPUTS[@]}"; do
            k=${inp#bench/}; k=${k#data/}
            l=$(load1); w=$(wall bench/gold "${ga[0]}" "$inp" "${ga[@]:1}")
            row gold "$k" "$name" 1 "$rep" "$l" "$w" "$(gst read)" "$(gst inner)" "$(gst out)" "$(gst total)"
        done
        echo "$name rep=$rep" >&2
    done
done

awk -F'\t' '
NR == 1 { next }
{ key = $3 "\t" $1 "\t" $2 "\t" $4; if (!(key in seen)) { seen[key] = 1; ord[++n] = key }
  for (i = 6; i <= 11; i++) v[key, i] = v[key, i] " " $i }
function med(s,   a, c, i, j, t) {
    c = split(substr(s, 2), a, " ")
    for (i = 2; i <= c; i++) { t = a[i]; for (j = i - 1; j >= 1 && a[j] + 0 > t + 0; j--) a[j + 1] = a[j]; a[j + 1] = t }
    return a[int((c + 1) / 2)]
}
END {
    printf "%-14s %-5s %-30s %3s %6s %7s %7s %7s %7s %7s\n", "command", "tool", "input", "t", "load", "wall", "read", "inner", "out", "pass"
    for (x = 1; x <= n; x++) {
        split(ord[x], k, "\t")
        printf "%-14s %-5s %-30s %3s %6s %7s %7s %7s %7s %7s\n", k[1], k[2], k[3], k[4],
            med(v[ord[x], 6]), med(v[ord[x], 7]), med(v[ord[x], 8]), med(v[ord[x], 9]), med(v[ord[x], 10]), med(v[ord[x], 11])
    }
}' "$OUT" | sort -s -k1,1
