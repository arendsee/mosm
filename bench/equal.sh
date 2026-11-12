#!/usr/bin/env bash
# Byte-for-byte comparison of two mosm builds on full-size inputs: every
# text render of stat, cstat and filter -c, at one thread and at the
# default thread count. Prints one line per command and exits nonzero on
# any difference.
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
# The output's digest, then the exit status; a failed run never matches.
digest() {
    local h
    h=$(guard "$@" 2>&1 | sha256sum | cut -c1-16; echo " ${PIPESTATUS[0]}")
    echo $h
}

CMDS=(
    "stat" "stat -g" "stat -G"
    "cstat -p" "cstat -c" "cstat -s" "cstat -C"
    "cstat -I -p" "cstat -I -c" "cstat -I -C"
    "filter -c GC_>_.45" "filter -c GGC_>_.7" "filter -c ATNRYKMBVD_>_.55"
    "filter -c LIV_>_.25" "filter -c ACGTN_>=_1"
)

bad=0
for dat in "$@"; do
    for t in 1 0; do
        for c in "${CMDS[@]}"; do
            # Underscores stand for the spaces inside a -c rule.
            read -r -a argv <<< "$c"
            argv=("${argv[@]//_/ }")
            a=$(digest "$OLD" --quiet "${argv[@]}" -t "$t" "$dat")
            b=$(digest "$NEW" --quiet "${argv[@]}" -t "$t" "$dat")
            mark=same
            [ "$a" = "$b" ] || { mark=DIFFER; bad=1; }
            [ "${a##* }" = 0 ] && [ "${b##* }" = 0 ] || { mark=FAILED; bad=1; }
            printf '%-7s %-28s -t %s  %s  %s %s\n' "$mark" "$c" "$t" "$(basename "$dat")" "$a" "$b"
        done
    done
done
exit $bad
