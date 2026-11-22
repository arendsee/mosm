#!/usr/bin/env bash
# IFile slice against the same elements read as a stream (B3 in
# BENCHMARK-FINDINGS.md). For each slice length, runs `cut 0:N` on a packet
# file opened as an IFile and on the same file through stdin (an IStream), in
# two output forms: `-f packet` (the slice alone) and the default FASTA
# render (slice plus render). Records wall, CPU, minor faults and the peak
# memory of each process (bench/procmem.py: VmHWM per process, the largest
# PSS sum over the tree, ru_maxrss of the largest child).
#
# Usage: bench/slice.sh [N...]   (default 1000 10000 100000 200000)
#   MOSM_BENCH_REPS=N   repetitions (default 3)
#   SLICE_MEM_MIB=M     memguard budget per run (default 4096)
#   SLICE_Z="3 0"       packet files to test, by compression level
# Lengths run in ascending order; a run that fails or is killed stops the
# larger lengths for that file. Writes bench/slice.tsv.
set -uo pipefail
cd "$(dirname "$0")/.."

NS=("$@"); [ ${#NS[@]} -gt 0 ] || NS=(1000 10000 100000 200000)
REPS=${MOSM_BENCH_REPS:-3}
MEM=${SLICE_MEM_MIB:-4096}
. bench/fasta.sh
FASTA=$(bench_fasta data/gencode.v50.transcripts.fa) || exit 1
OUT=bench/slice.tsv
ERR=bench/slice.err

guard() { /work/scripts/memguard -q -m "$MEM" -t 600 -- "$@"; }
load1() { cut -d' ' -f1 /proc/loadavg; }

for z in ${SLICE_Z:-3 0}; do
    dat=bench/gencode.v50.transcripts.z$z.dat
    if [ ! -s "$dat" ]; then
        [ "$z" = 3 ] && [ -s bench/gencode.v50.transcripts.dat ] \
            && ln -s gencode.v50.transcripts.dat "$dat" \
            || /work/scripts/memguard -q -m 8192 -t 1200 -- \
                   ./mosm --quiet -f packet -z "$z" convert "$FASTA" > "$dat"
    fi
done

printf 'form\tsource\tz\tn\trep\tload1\twall\tuser\tsys\tminflt\tmaxrss_kb\tpss_max_kb\tout_bytes\tprocs\n' > "$OUT"

for z in ${SLICE_Z:-3 0}; do
    dat=bench/gencode.v50.transcripts.z$z.dat
    for form in packet fasta; do
        fmt=(); [ "$form" = packet ] && fmt=(-f packet)
        for src in ifile stream; do
            for n in "${NS[@]}"; do
                ok=1
                for rep in $(seq "$REPS"); do
                    tmp=bench/slice.out
                    if [ "$src" = ifile ]; then
                        cmd=(./mosm --quiet "${fmt[@]}" cut "0:$n" "$dat"); in=()
                    else
                        cmd=(./mosm --quiet "${fmt[@]}" cut "0:$n" /dev/stdin); in=(-i "$dat")
                    fi
                    l=$(load1)
                    if ! guard python3 bench/procmem.py "${in[@]}" -o "$tmp" -- "${cmd[@]}" 2> "$ERR"; then
                        echo "FAIL $form $src z$z n=$n: $(grep -v '^BENCH' "$ERR" | head -n 2)" >&2
                        ok=0; break
                    fi
                    m=$(tail -n 1 "$ERR")
                    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$form" "$src" "$z" "$n" "$rep" "$l" \
                        "$(cut -f1-6 <<< "$m")" "$(stat -c %s "$tmp")	$(cut -f7 <<< "$m")" >> "$OUT"
                done
                [ $ok = 1 ] || break
            done
        done
    done
done
rm -f bench/slice.out
cut -f1-13 "$OUT"
