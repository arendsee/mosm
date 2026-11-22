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
