#!/usr/bin/env bash
# A/B timing of two mosm builds on the same packet files. Runs alternate
# between the builds, and which build goes first alternates by repetition,
# so drift in machine load falls on both.
#
# Usage: bench/ab.sh OLD_MOSM NEW_MOSM PACKET...
#   MOSM_AB_REPS=N   repetitions (default 5)
# Writes bench/ab.tsv (one row per run) and prints, per command, the median
# of each build and NEW/OLD. Columns: wall and cpu (user+sys of the whole
# process tree) in seconds, rss the largest single process in MiB, and the
# summed rd / batch / run benchmark labels. Output goes to /dev/null.
#
# A summary line is marked:
#   LOAD  the median load1 over its runs exceeded 4
#   DRIFT a control command (filter, filter -l) moved more than 5%, so
#         every ratio of that input and thread count is suspect
# and the run aborts if the installed morloc runtime changes under it.
set -uo pipefail
# Paths are resolved before the cd below, so they may be relative to the
# caller's directory.
args=()
for a in "$@"; do args+=("$(readlink -f -- "$a")"); done
set -- "${args[@]}"
cd "$(dirname "$0")/.."

[ $# -ge 3 ] || { echo "usage: $0 OLD_MOSM NEW_MOSM PACKET..." >&2; exit 2; }
OLD=$1 NEW=$2
shift 2
REPS=${MOSM_AB_REPS:-5}
OUT=bench/ab.tsv
ERR=bench/ab.err

runtime_id() {
    morloc --version
    sha256sum /opt/morloc/lib/libmorloc.so "$(command -v morloc-nexus)" | cut -c1-16
}
ID0=$(runtime_id)

# wall user+sys maxrss_kib exit_status of a command, stdout discarded,
# stderr to $ERR. The clock runs inside memguard, so memguard's polling
# interval does not round the wall time and its own CPU is not counted.
measure() {
    /work/scripts/memguard -q -m 8192 -t 1200 -- python3 -I -c '
import os, resource, subprocess, sys, time
t = time.monotonic()
with open(sys.argv[1], "wb") as err:
    rc = subprocess.call(sys.argv[2:], stdout=subprocess.DEVNULL, stderr=err)
w = time.monotonic() - t
r = resource.getrusage(resource.RUSAGE_CHILDREN)
print(f"{w:.3f} {r.ru_utime + r.ru_stime:.3f} {r.ru_maxrss} {rc}")
' "$ERR" "$@"
}

lab() { awk -F'\t' -v g="$1" '$1=="BENCH" && $2==g {s+=$9; f=1} END{if(f) printf "%.3f", s; else printf "-"}' "$ERR"; }

SPECS=(
    "stat" "stat -g" "cstat -p" "cstat -s" "cstat -C"
    "filter -c GC_>_.45"
    "control:filter" "control:filter -l 1000"
)

for dat in "$@"; do cat "$dat" > /dev/null; done

printf 'build\tinput\tcmd\tthreads\trep\tload1\twall\tcpu\trss_mib\trd\tbatch\trun\trc\n' > "$OUT"
for rep in $(seq "$REPS"); do
    if [ $((rep % 2)) = 1 ]; then ORDER=("old|$OLD" "new|$NEW"); else ORDER=("new|$NEW" "old|$OLD"); fi
    for dat in "$@"; do
        for spec in "${SPECS[@]}"; do
            name=${spec#control:}
            read -r -a argv <<< "$name"
            argv=("${argv[@]//_/ }")
            for t in 0 1; do
                for b in "${ORDER[@]}"; do
                    build=${b%%|*} exe=${b#*|}
                    load=$(cut -d' ' -f1 /proc/loadavg)
                    read -r wall cpu rss rc <<< "$(measure "$exe" "${argv[@]}" -t "$t" "$dat")"
                    [ "$rc" = 0 ] || { echo "FAILED: $build $spec -t $t $dat" >&2; grep -v '^BENCH' "$ERR" | head -n 3 >&2; }
                    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$build" "$(basename "$dat")" "$spec" "$t" "$rep" \
                        "$load" "$wall" "$cpu" "$((rss / 1024))" "$(lab rd)" "$(lab batch)" "$(lab run)" "$rc" >> "$OUT"
                done
            done
        done
        echo "rep $rep $(basename "$dat") done" >&2
    done
    [ "$(runtime_id)" = "$ID0" ] || { echo "ABORT: the installed morloc runtime changed during the run" >&2; exit 1; }
done

awk -F'\t' '
NR == 1 { next }
{ key = $2 "\t" $3 "\t" $4
  if (!(key in seen)) { seen[key] = 1; ord[++n] = key }
  for (i = 6; i <= 12; i++) v[key, $1, i] = v[key, $1, i] " " $i
  if ($13 != 0) failed[key] = 1 }
function med(s,   a, c, i, j, t) {
    c = split(substr(s, 2), a, " ")
    for (i = 2; i <= c; i++) { t = a[i]; for (j = i - 1; j >= 1 && a[j] + 0 > t + 0; j--) a[j + 1] = a[j]; a[j + 1] = t }
    return a[int((c + 1) / 2)]
}
function ratio(a, b) { return (a == "-" || b == "-" || a + 0 == 0) ? "-" : sprintf("%.2f", b / a) }
END {
    for (x = 1; x <= n; x++) {
        split(ord[x], k, "\t")
        if (k[2] ~ /^control:/) {
            c0 = med(v[ord[x], "old", 8])
            r = c0 + 0 > 0 ? med(v[ord[x], "new", 8]) / c0 : 1
            if (r > 1.05 || r < 0.95) drift[k[1], k[3]] = 1
        }
    }
    printf "%-24s %-26s %2s %5s  %-23s %-23s %-17s %-17s %-11s\n", "input", "command", "t", "load",
        "wall old new (new/old)", "cpu old new (new/old)", "rd old new", "batch old new", "rss MiB"
    for (x = 1; x <= n; x++) {
        split(ord[x], k, "\t"); o = ord[x]
        w0 = med(v[o, "old", 7]); w1 = med(v[o, "new", 7]); c0 = med(v[o, "old", 8]); c1 = med(v[o, "new", 8])
        l = med(v[o, "old", 6] v[o, "new", 6])
        mark = (l + 0 > 4 ? " LOAD" : "") ((k[1] SUBSEP k[3]) in drift ? " DRIFT" : "") (o in failed ? " FAILED" : "")
        printf "%-24s %-26s %2s %5s  %6s %6s (%5s)  %6s %6s (%5s)  %7s %7s  %7s %7s  %5s %5s%s\n", k[1], k[2], k[3], l,
            w0, w1, ratio(w0, w1), c0, c1, ratio(c0, c1), med(v[o, "old", 10]), med(v[o, "new", 10]),
            med(v[o, "old", 11]), med(v[o, "new", 11]), med(v[o, "old", 9]), med(v[o, "new", 9]), mark
    }
}' "$OUT"
