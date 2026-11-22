# mosm benchmarks

`bench/run.sh [FASTA]` builds `mosm`, converts the FASTA to a stream file
once (timed), then runs each command at `--threads 1` and `--threads 0` (one
worker per core), `MOSM_BENCH_REPS` times each (default 3). It writes
`bench/results.tsv`, one row per run, and prints a summary via
`bench/summarize.sh`.

Two clocks:

- `wall_s`: wall time of the whole run, pools included.
- `batch_*`: morloc's own benchmark rows. The parallel stage of every
  streaming command is labeled `batch@...` (`batch@pmapWith`,
  `batch@compBatchPar`; groups in `lib/filter.yaml`, `lib/stat.yaml`, row
  format in `main.yaml`), so the pool times every call of it -- one call per batch
  of the stream -- and the nexus reports count, mean, min, max and total on
  stderr at exit. Silence the rows in ordinary use with `mosm --quiet`.
  For `filter` the label covers the predicate pass only; moving the
  survivors into the output batch falls in the out stage.

Two more labels split a run: `rd@pull` times each pull of a batch (read,
decompress, decode) and `run@psbatch` (`run@psfilterBatch` for filter) the
whole streaming pass (it ends when the last batch is queued, not written;
BENCHMARK-FINDINGS.md, C10).
`bench/stages.sh` uses them to report read, inner and out stages beside a
conventional C++ baseline (`bench/gold.cpp`) on plain, gzip and zstd FASTA.

When the FASTA is missing, `run.sh`, `analyze.sh`, `stages.sh` and
`slice.sh` decompress `FASTA.gz` once into `$MOSM_BENCH_CACHE` (default
`bench/`). `equal.sh` and `ab.sh` take stream files and need no FASTA.

## gencode.v50.transcripts.fa, 2026-11-21 (mosm at 56d6184)

1.5 GB FASTA, 670,670 transcripts, 1.48 G bases; 6 cores / 12 threads,
shared, load about 2. Stream file written at `-z 3`: 100 MB, 98 batches of
about 16 MiB of payload. morloc 0.112.0. Medians of 3.

`bench/run.sh`:

    command               threads wall_med_s  batch_tot_s  speedup
    convert                     -      2.742            -        -
    cut                         -      0.880            -        -
    filter-none                 1      2.110        0.339    1.00x
    filter-none                 0      2.112        0.385    1.00x
    filter-length               1      1.493        0.209    1.00x
    filter-length               0      1.698        0.278    0.88x
    filter-composition          1      1.695        0.329    1.00x
    filter-composition          0      1.709        0.323    0.99x
    stat                        1      1.058        0.014    1.00x
    stat                        0      1.065        0.087    0.99x
    cstat                       1      1.478        0.390    1.00x
    cstat                       0      1.484        0.270    1.00x

`bench/stages.sh`, mosm on the stream file against gold on the zstd FASTA
(wrapped at 60 columns, and one line per sequence), seconds:

    command        mosm t=1: wall  read  inner   out   gold .fa.zst  gold oneline .zst
    filter-none              1.906 0.501 0.338 0.970          1.848              1.253
    filter-length            1.692 0.526 0.218 0.681          1.868              1.246
    filter-comp              1.486 0.514 0.288 0.493          2.656              2.052
    stat                     0.854 0.567 0.013 0.111          1.851              1.245
    cstat-p                  1.475 0.540 0.355 0.321          2.254              1.447

gold's `cstat` then built one histogram per sequence; it now counts into
one accumulator, which cuts its inner stage from about 0.39 to 0.14 s.

Reading it:

- Threads buy nothing on wall time: the parallel stage is 1-25% of a run,
  and at `-t 0` it is often slower than at `-t 1`, because the threads are
  started anew for every batch.
- The pull costs about 0.5 s for any command. For the filters the larger
  cost is the out stage, rendering survivors as FASTA and writing them,
  which gold does in under 0.1 s.
- Against gold on 60-column zstd FASTA, mosm is faster on every command but
  filter-none. Against one-line zstd FASTA it is faster on `stat` and
  filter-comp, level on `cstat -p`, and 36-52% slower on filter-length and
  filter-none, where the out stage dominates.

Analyses of each stage, with prototypes, are in /work/plans/mosm-perf.

## gencode.v50.transcripts.fa, 2026-11-22 (mosm at b9829d9)

Same machine and input, load about 1.1-1.3. morloc dev 01d0286e0
(two-thread decode-ahead, raw stdout without a text rescan, runtime leaf
copy, custodian stop wake, persistent worker pool). Medians of 3.

Wall times before this date were taken outside memguard, whose polling
rounds each run up to the next 0.2 s step (plus about 35 ms); `run.sh` and
`stages.sh` now start the clock inside it, as `ab.sh` did. The labeled
stages were never affected, so the comparison with 2026-11-21 uses their
sum.

`bench/stages.sh`, seconds:

    command        mosm t=1: wall   read  inner   out   sum [11-21 sum]  t=0 wall  gold .fa.zst  gold oneline .zst
    filter-none              1.415  0.426 0.004 0.916  1.346 [1.809]     1.416         1.802              1.127
    filter-length            1.127  0.430 0.008 0.623  1.061 [1.425]     1.142         1.778              1.107
    filter-comp              1.153  0.444 0.213 0.422  1.079 [1.295]     1.080         2.615              1.906
    stat                     0.838  0.612 0.006 0.126  0.744 [0.691]     0.741         1.773              1.090
    cstat-p                  0.827  0.478 0.206 0.092  0.776 [1.216]     0.719         1.851              1.182

`bench/ab.sh` of mosm 56d6184 against b9829d9 on the same runtime (5
repetitions), so only the mosm changes show: `cstat` 0.67-0.70x wall and
0.61-0.79x CPU (per-span counting); `filter -c` 0.97x, its predicate pass
0.27 -> 0.10 s at `-t 0`; the unfiltered and `-l` filters 0.93-0.97x
(survivors moved, chunked FASTA output). `stat` is unchanged. The `control:`
rows are filters, which these changes also touch, so their DRIFT marks do
not apply.

Reading it:

- mosm on its stream file is faster than gold on 60-column zstd FASTA on
  every command. Against one-line zstd FASTA it is faster on filter-comp,
  stat and cstat, level on filter-length, and 26% slower on filter-none,
  where the out stage (0.9 s) still dominates.
- `-t 0` no longer costs anything, and it helps every command with a
  parallel stage.
- `stat`'s read stage at `-t 1` is 0.61 s, against 0.57 s on 2026-11-21 and
  0.51 s at `-t 0`; the other commands read in 0.43-0.48 s. Not yet
  explained.
