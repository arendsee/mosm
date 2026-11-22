#!/usr/bin/env bash
# Byte-for-byte comparison of two mosm builds on full-size inputs: every
# text render of stat, cstat and filter -c, at one thread and at the
# default thread count. Each side shows the digest of stdout, its byte
# count, the exit status and the digest of stderr. Prints one line per
# command and exits nonzero on any difference, failed run or empty stdout:
# a run that prints nothing proves nothing.
#
# Usage: bench/equal.sh OLD_MOSM NEW_MOSM PACKET...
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

guard() { /work/scripts/memguard -q -m 8192 -t 1200 -- "$@"; }
ERRF=$(mktemp) && SUMF=$(mktemp) || exit 2
trap 'rm -f "$ERRF" "$SUMF"' EXIT
# "<stdout digest> <bytes> <rc> <stderr digest>". If the digest itself
# fails, rc reads py<status>, which never matches 0.
digest() {
    local st
    guard "$@" 2> "$ERRF" | python3 -Ic '
import hashlib, sys
h, n = hashlib.sha256(), 0
for b in iter(lambda: sys.stdin.buffer.read(1 << 20), b""):
    h.update(b); n += len(b)
print(h.hexdigest()[:16], n)' > "$SUMF"
    st=("${PIPESTATUS[@]}")
    if [ "${st[1]}" = 0 ] && [ -s "$SUMF" ]; then
        echo "$(cat "$SUMF") ${st[0]} $(sha256sum < "$ERRF" | cut -c1-8)"
    else
        echo "- -1 py${st[1]} -"
    fi
}

# Every filter rule prints something on both DNA (gencode) and protein
# (at.faa) input. On DNA, GC, GGC and ATNRYKMBVD are selective, while the
# LIV and twenty-amino-acid rules keep every record (DNA letters are all
# in that set). On protein every rule is selective; the last one, at its
# boundary of 1, keeps only records drawn wholly from the 20 letters.
CMDS=(
    "stat" "stat -g" "stat -G"
    "cstat -p" "cstat -c" "cstat -s" "cstat -C"
    "cstat -I -p" "cstat -I -c" "cstat -I -C"
    "filter -c GC_>_.45" "filter -c GGC_>_.7" "filter -c ATNRYKMBVD_>_.55"
    "filter -c LIV_<=_.25" "filter -c ACDEFGHIKLMNPQRSTVWY_>=_1"
)

bad=0
for dat in "$@"; do
    for t in 1 0; do
        for c in "${CMDS[@]}"; do
            # Underscores stand for the spaces inside a -c rule.
            read -r -a argv <<< "$c"
            argv=("${argv[@]//_/ }")
            read -r ha na rca ea <<< "$(digest "$OLD" --quiet "${argv[@]}" -t "$t" "$dat")"
            read -r hb nb rcb eb <<< "$(digest "$NEW" --quiet "${argv[@]}" -t "$t" "$dat")"
            a="$ha $na rc=$rca err=$ea" b="$hb $nb rc=$rcb err=$eb"
            mark=same
            [ "$a" = "$b" ] || { mark=DIFFER; bad=1; }
            [ "$na" -gt 0 ] && [ "$nb" -gt 0 ] || { mark=EMPTY; bad=1; }
            [ "$rca" = 0 ] && [ "$rcb" = 0 ] || { mark=FAILED; bad=1; }
            printf '%-7s %-28s -t %s  %s  %s %s\n' "$mark" "$c" "$t" "$(basename "$dat")" "$a" "$b"
        done
    done
done
exit $bad
