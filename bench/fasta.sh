# Sourced by run.sh, analyze.sh, stages.sh and slice.sh. `bench_fasta PATH`
# prints a readable plain FASTA for PATH: PATH itself, or else PATH.gz
# decompressed into $MOSM_BENCH_CACHE (default bench/; a relative path is
# taken from the repo root), where later runs reuse it until PATH.gz is
# newer.
bench_fasta() {
    local fa=$1 gz=$1.gz cached part
    if [ -r "$fa" ]; then printf '%s\n' "$fa"; return 0; fi
    [ -r "$gz" ] || { echo "no such FASTA: $fa (nor $gz)" >&2; return 1; }
    cached=${MOSM_BENCH_CACHE:-bench}/$(basename "$fa")
    if [ ! -s "$cached" ] || [ "$gz" -nt "$cached" ]; then
        echo "decompressing $gz to $cached" >&2
        mkdir -p "$(dirname "$cached")" || return 1
        part=$(mktemp "$cached.part.XXXXXX") || return 1
        /work/scripts/memguard -q -m 1024 -t 1200 -- \
            sh -c 'gzip -dc "$1" > "$2" && mv "$2" "$3"' gunzip "$gz" "$part" "$cached" \
            || { rm -f "$part"; echo "cannot decompress $gz" >&2; return 1; }
    fi
    printf '%s\n' "$cached"
}
