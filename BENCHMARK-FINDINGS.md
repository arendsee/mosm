# mosm benchmark findings (2026-11-08)

The 2026-11-21 analyses of each stage (output path, read path CPU,
survivor copies, thread starts, cstat, fixed overhead), with prototypes and
a newer baseline, are in /work/plans/mosm-perf.

morloc 0.112.0, mosm at the working tree of 2026-11-08 (the uncommitted
NamedSeq / bio-cpp migration). Data: `data/gencode.v50.transcripts.fa`, 1.58 GB,
670,670 transcripts (not 1.2M as `bench/README.md` says), 1.48 G bases. 12
cores, 14 GiB, shared with another session. Load averages ranged from 3 to 17
during the runs. Every table gives its load, and numbers taken at load ~11 run
about 30-60% higher than at load ~3. The cleanest set is the "final" run at
load 3-4 (section 3).

## 1. What the existing benchmarks compare

`bench/run.sh` (summarized by `bench/summarize.sh`):

- Builds mosm. Times `convert` (FASTA to packet, `-z 3`) 3 times, then runs
  `cut 0:100000`, `filter` (none / length / composition), `stat` and `cstat -p`
  on the packet file at `--threads 1` and `--threads 0` (12 workers).
- Records two clocks:
  - **`wall_s`**: wall time of the whole process, including nexus and pool
    start, open, pull, compute, render and write to /dev/null.
  - **`batch_*`**: the morloc benchmark label on the per-batch parallel call
    (`batch@pfilterWith` / `batch@pmapWith` then; now `batch@pmapWith`, and
    `batch@compBatchPar` for cstat). This is per-batch compute only: 98
    calls, one per 16 MiB sub-packet.
- The reported "speedup" is the median wall time at `-t 1` divided by the one
  at `-t 0`.

So the only comparison it makes is **mosm against itself at two thread
counts**. Nothing in `bench/` measures the conventional approach (reading
compressed FASTA), and nothing splits a run into read / compute / output.
`bench/analyze.sh` differences commands to estimate the stages, but it also
never leaves morloc.

### Is it fair?

| Issue | Effect |
|---|---|
| No baseline | It cannot answer "packet file vs FASTA.gz". `convert` is timed but compared with nothing. |
| `-t 1` is not single-threaded | The runtime decompresses zstd frames on up to 16 worker threads and decodes the next sub-packet on a read-ahead thread. The nexus is a second process. At `-t 1`, `filter` uses 5.8 CPU-s for 3.1 s of wall time (section 4). A "1 thread" row is not a single-threaded program. |
| Thread scaling on a shared machine | `-t 0` asks for 12 workers on a box at load 10, so the "speedup" column mostly measures the other session. |
| Wall time is mostly not the parallel stage | The speedup is Amdahl-bounded by read and output, which threads do not touch. This is correct, but the column is easy to misread as compute scaling. |
| `batch` label scope | It excludes `@next` decode, render and write. It includes thread spawn per batch and survivor copies (both overheads, not work). |
| `run` label scope | It ends when the last batch is *queued*. The nexus drain to stdout, process start and stop, and the whole-list gather of `stat` / `cstat -s` fall outside it (see wall - pass below). |
| `cut 0:100000` | It goes down the random-access IFile path, which is pathologically slow and memory-hungry (section 5, B3). It does not represent streaming. |
| Stale docs | `bench/README.md` gives 2026-09-11 numbers for the old `Seq` type and the old batch size, and the wrong record count. |
| Guards | `Makefile` and `bench/analyze.sh` still use `ulimit -v`, which the `run.sh` comment says fails pool runs at random. Only `run.sh` moved to memguard. |

## 2. New benchmark: per stage, mosm against a conventional baseline

Added:

- **`bench/gold.cpp`**: a plain C++ program that reads FASTA (plain, `.gz` via
  zlib `gzread`, `.zst` via libzstd streaming) with a memchr line reader. It
  makes batches of at least 1 MiB of `{std::string, std::vector<uint8_t>}`,
  the same struct mosm uses, runs **the same per-sequence algorithm** as mosm
  (it includes mosm's `stat.hpp`), and writes the same output. It times its
  own stages: `read` (read, decompress, parse), `inner`, `out` (render and
  fwrite) and `total`. On the full data its output is byte-identical to mosm
  for `filter` (none, `-l/-s`, `-c`) and `cstat -p`. `stat` and `cut` match on
  the test fixture.
- **A `rd` benchmark label** on the pull (`rd@pull fi` in `filter.loc` and
  `stat.loc`; group `rd` in `lib/*.yaml`). With it, a mosm run now reports
  `rd` (read + decompress + decode, per batch), `batch` (inner) and `run`
  (pass). Output is pass - rd - batch.
- **`bench/stages.sh`**: builds both programs and makes the inputs once:
  - the packet file `-z 3`;
  - FASTA as distributed: plain, gzip -6, zstd -3;
  - the same FASTA with one line per sequence: plain, gzip -6, zstd -3.

  It runs every command on every input, writes `bench/stages.tsv` (with load1
  per row) and prints medians.

Inputs:

| Input | Size | Time to make |
|---|---|---|
| FASTA, 60-column lines | 1,576 MB | - |
| FASTA.gz (gzip -6) | 215 MB | 124 s |
| FASTA.zst (zstd -3) | 191 MB | 6 s |
| FASTA.zst (zstd -6) | 169 MB | 22 s |
| one-line FASTA.gz (gzip -6) | 115 MB | 80 s |
| one-line FASTA.zst (zstd -3) | 98.6 MB | 4.5 s |
| one-line FASTA.zst (zstd -6) | 91 MB | 11.4 s |
| **mosm packet `-z 3`** | **100.5 MB** | **7.0 s** (`mosm convert`, load 10) |
| mosm packet `-z 0` | 1,615 MB | 9.4 s |

**The packet file is half the size of FASTA.zst and 2.1x smaller than
FASTA.gz.** This is a real win of the morloc approach. FASTA is stored wrapped
(60-80 columns) everywhere; that is the format's convention, so the wrapped
files are the baseline. The packet format stores each sequence as one
length-prefixed byte vector, so it never carries the line breaks. Those
breaks cost a lot: gencode isoforms share exons, but in each copy the
newlines fall at a different offset, which breaks zstd's long matches.
morloc's `-z 3` is zstd level 6 in independent 2 MiB frames
(`morloc-runtime-types/src/compression.rs:447-460`), with no filters, so the
codec is ordinary; the gain comes from the representation.

The one-line FASTA inputs are not a real-world baseline. They are an
ablation: they isolate how much of the packet path's advantage comes from
the stored representation (unwrapped bases) and how much from the runtime
(no parsing, parallel decompression). Unwrapped, plain zstd -3 gives
98.6 MB, about the same as the packet file, which confirms that the size
gain is the representation.

## 3. Results

The "final" run: load 3-4, 3 interleaved repetitions, medians, seconds,
`-t 1` unless noted. "orig" is the tree as found. "fixed" has the mosm changes
of section 6. Gold inputs here are the 60-column FASTA. In this run plain
`.fa` was still in the page cache.

| command | build/input | wall | read | inner | out | pass | wall - pass |
|---|---|---|---|---|---|---|---|
| filter-none | mosm orig | 3.86 | 0.60 | 1.57 | 1.49 | 3.65 | 0.21 |
| | mosm fixed | **2.83** | 0.60 | **0.39** | 1.54 | 2.53 | 0.30 |
| | mosm fixed `-t 0` | 2.83 | 0.59 | 0.45 | 1.52 | 2.56 | 0.27 |
| | gold .fa | 1.86 | 1.56 | 0.01 | 0.16 | 1.77 | |
| | gold .fa.gz | 3.67 | 3.22 | 0.01 | 0.17 | 3.46 | |
| | gold .fa.zst | 2.25 | 1.95 | 0.01 | 0.14 | 2.14 | |
| filter-length | mosm orig | 2.99 | 0.63 | 1.01 | 1.16 | 2.80 | |
| | mosm fixed | **2.15** | 0.58 | **0.22** | 1.08 | 1.88 | |
| | gold .fa.gz / .zst | 3.26 / 2.05 | 3.03 / 1.81 | 0.01 | 0.07 | | |
| filter-comp | mosm orig | 3.18 | 0.61 | 1.36 | 0.89 | 2.86 | |
| | mosm fixed | **2.57** | 0.56 | **1.04** | 0.77 | 2.37 | |
| | mosm fixed `-t 0` | 1.96 | 0.56 | 0.36 | 0.80 | 1.73 | |
| | gold .fa.gz / .zst | 4.06 / 2.66 | 2.90 / 1.68 | 0.85 | 0.05 | | |
| stat | mosm orig | 1.70 | 0.63 | 0.11 | 0.25 | 0.99 | 0.71 |
| | mosm fixed | 1.48 | 0.57 | 0.09 | 0.20 | 0.87 | 0.62 |
| | gold .fa.gz / .zst | 3.27 / 2.06 | 2.93 / 1.79 | 0.07 | 0.04 | | |
| cstat-p | mosm orig | 2.50 | 0.57 | 1.35 | 0.32 | 2.24 | |
| | mosm fixed | **2.08** | 0.51 | **1.07** | 0.24 | 1.81 | |
| | mosm fixed `-t 0` | 1.28 | 0.55 | 0.34 | 0.27 | 1.14 | |
| | gold .fa.gz / .zst | 4.47 / 3.06 | 3.11 / 1.79 | 1.0-1.1 | 0 | | |

Ablation, one-line FASTA, a non-standard input that removes the line-break
penalty from the baseline (load ~11, same run for both, so compare within
the table only):

| command | mosm fixed (packet) | gold one-line .fa | gold one-line .gz | gold one-line .zst |
|---|---|---|---|---|
| filter-none wall (read / out) | 3.46 (0.77 / 1.83) | 2.50 (1.99 / 0.24) | 4.12 (3.57 / 0.29) | 2.90 (2.32 / 0.26) |
| filter-comp wall | 3.79 | 3.71 | 5.12 | 4.11 |
| stat wall | 2.66 | 2.53 | 3.95 | 2.94 |
| cstat-p wall | 2.81 | 3.70 | 5.34 | 4.79 |

Decode only (gold `decomp` / `read`, load ~10). Decompression alone takes
2.6-2.9 s for zstd and 3.8-4.3 s for gzip. Parsing adds 0.8-1.8 s on top.
mosm's `rd` for the same 1.48 G bases: **0.6-0.85 s**.

### What the numbers say

- **Read stage: the packet file wins by 3-5x on wall time.** It takes
  0.6 s, against 1.8-2.3 s for zstd FASTA and 3-3.6 s for FASTA.gz. Two things
  contribute:
  - no parsing (bases are already length-prefixed byte vectors);
  - frame-parallel decompression with one sub-packet of read-ahead.

  Some of the win is threads, not format (section 4).
- **Inner stage: after the fixes, mosm is within 0-25% of native C++** for
  real work (`filter -c`: 1.04 vs 0.85; `cstat`: 1.07 vs 1.0-1.1). For a
  trivial predicate it is still 20-40x native (0.22-0.39 s vs 0.01 s). That is
  pure overhead: survivor copies plus about 5 wrapper frames per element.
- **Output stage: mosm is 10x slower than fwrite.** That is 1.5 s against
  0.15 s to emit 1.5 GB of FASTA, and it is now the largest single term in
  every `filter` run. Wall - pass adds another 0.2-0.3 s of nexus drain. This
  is the runtime (section 5, C1).
- **Whole-list renders** (`stat`, `cstat -s`/`-C`) pay 0.6-0.7 s after the
  pass at low load (1.3-1.8 s at high load) for the temp-file gather.
- **Totals.**
  - mosm beats FASTA.gz on every command, by 1.3-2.2x on wall.
  - mosm ties or beats 60-column zstd FASTA, except on output-heavy
    `filter-none`.
  - In the one-line ablation, which gives the baseline the packet file's
    representation for free, mosm still wins `cstat` (1.7x) and ties or
    loses `filter`/`stat` on wall. So on wrapped FASTA, part of mosm's
    read-stage lead is the representation, and the output stage is what
    keeps the rest from showing in the totals.
- **Threads.** `-t 0` helps only where per-element work is real (`filter -c`
  1.3x, `cstat` 1.6x on wall). For trivial work it is slower than `-t 1`,
  because fresh threads are spawned per batch (`filter-length` inner 0.22 ->
  0.29).

## 4. CPU time (fairness)

Load 5.4, `time` (real / user / sys):

| run | real | user + sys |
|---|---|---|
| mosm filter -t 1 | 3.14 | 5.80 |
| mosm filter -t 0 | 3.15 | 5.87 |
| mosm stat -t 1 | 2.32 | 3.82 |
| mosm cstat -p -t 1 | 2.33 | 3.87 |
| gold filter, one-line .zst | 2.04 | 2.04 |
| gold stat, one-line .zst | 2.12 | 2.12 |
| gold filter, .fa.gz | 5.03 | 4.84 |
| gold stat, .fa.gz | 4.74 | 4.73 |

Gold is single-threaded, so its CPU time is its wall time: about 2.1-2.3 s
for wrapped FASTA.zst (section 3) and 4.7-4.8 s for FASTA.gz. On CPU, mosm
uses about 2.5x what wrapped zstd FASTA needs (2.8x against the one-line
ablation) and about the same as FASTA.gz. Compare wall times with this in
mind: the packet path's wall-time lead comes from two sources, the smaller
unwrapped representation (half the bytes to decompress, no parsing) and
the runtime parallelizing decompression for free. The CPU gap is runtime
overhead (output copies, wrapper frames), not a cost of the format. The gold
baseline is also deliberately conventional:
- zlib, not libdeflate, isa-l or zlib-ng (2-3x faster gzip decode);
- a memchr parser, not SIMD;
- single-threaded.

A tuned baseline (libdeflate plus a parallel decompressor such as `pzstd` or
`bgzip -@`) would close much of the wall gap.

## 5. Bottlenecks in morloc (compiler, runtime, libraries)

Read from the generated pool (`mosm-build/pools/cpp/pool.cpp`) and the
runtime source; the profiled ones are marked as measured. Ordered by measured
or estimated impact on mosm. Nothing here was changed.

### Bugs found (report first)

- **B1. CORRECTNESS: a non-UTF-8 byte makes the whole output batch vanish,
  with exit 0.** Measured. Repro:
  ```
  printf '>a\nACGT\n>bin\nAC\xffGT\n>b\nGGCC\n' > u.fa
  mosm -f packet convert u.fa > u.dat
  mosm filter u.dat    # prints nothing, exit 0
  mosm cut 1 u.dat     # prints nothing
  ```
  Records `a` and `b` disappear too. The cause (read, not traced at run
  time): the stdout path ends in `read_str`, which does
  `from_utf8(...).unwrap_or("")` (compiler `data/rust/morloc-runtime/src/json.rs:80-82`) on the Raw body.
  It affects every `@render ... @stream` Str output in every morloc program.
- **B2. mosm: `filter` with no options dropped zero-length records.** With no
  `-c`, the empty rule computed 0/0 = NaN, and `NaN <= 1.0` is false.
  **Fixed** by the section 6 change, which skips the composition test when no
  rule is given. With `-c` given, an empty record still tests NaN and is
  dropped for every comparator; that is left as is.
- **B3. IFile `cut` uses about 7x its output in memory and is about 3x slower
  than the stream path.** Measured:
  - `cut 0:100000`: 2.5 s and a 1.67 GB peak for 240 MB of output.
    `cut 0:200000`: 5.1 s and a 3.47 GB peak. The same slices through stdin
    (stream path) take 0.9 s and 1.5 s.
  - `-z 0` is just as slow, so the cost is not decompression. strace puts 52%
    of syscall time in 55 `madvise` calls (8.5 s summed over threads): new SHM
    volumes doubling and being pre-faulted (`MADV_POPULATE_WRITE`) to hold the
    whole slice, then the whole rendered string.
  - `cut 0:` on the full file would need about 11 GB and take the machine
    down without memguard; not run.
  - The bench's `cut 0:100000` row times this path.

### Compiler / runtime / library changes, prioritized

1. **C1. stdout path for `@render @stream` (runtime).** 1.5 s vs 0.15 s; the
   largest remaining term.
   - After `toFastaEntries`, each batch's text is copied about 6-7 times:
     1. the initializer-list copy `std::vector<std::string> n = {s};`;
     2. `to_voidstar` into a SHM staging block;
     3. `append_one_element` into the slot write buffer;
     4. custodian `compact`;
     5. `send_stdio` concat;
     6. nexus `materialize` into SHM again;
     7. the UTF-8 scan (B1), then `write(2)`.
   - Fix: write Raw bodies straight from the queue block with `writev`, drop
     the UTF-8 check, and serialize `[Str]` directly into the write buffer.
   - The initializer-list copy (`pool.cpp` `m30070`) is a one-line codegen fix
     (move into the vector).
2. **C2. Closure parameters are by value (compiler).** Function-typed
   arguments are lowered to `std::function<R(T)>`, not `std::function<R(const
   T&)>`, so every call copies its argument.
   - In the original filter that was **two full copies of `bases` per
     sequence**, through `ltf`/`stf`, even for `const True`.
   - In `cstat` it was a full NamedSeq copy per sequence, because `toHist` is
     chosen by a guard.
   - mosm now avoids both (section 6), and that alone cut filter-none's inner
     stage from 1.57 to 0.39 s. Every morloc program that passes a closure over
     vectors pays this.
3. **C3. `pfilterWith` / `psfilterNative` copy every survivor (parallel-cpp +
   compiler).**
   - `out.push_back(xs[j])` with no reserve. The batch arrives as an rvalue
     (`psbatch` moves it), but the generated manifold takes `const&`, so the
     move is lost.
   - This is most of filter-none's remaining 0.39 s inner time (gold: 0.01).
   - Fix: an rvalue overload that moves the survivors, and pass owned last-use
     arguments by value.
4. **C4. Whole-list render through a temp file (runtime).**
   - `stat`/`cstat -s` write every batch to a tmpfile OStream, close it,
     `_mlc_load` the whole list into SHM, then `from_voidstar` it into the
     heap.
   - Cost: 0.6-0.7 s after the pass for `stat`'s ~50 MB list. The
     "1.8 s" first given for `cstat -s` was an extrapolation; measured in
     section 8, gathering its 1.37 GB list took 11-29 s and 2.9 GB.
   - Producer and handler share a pool, so gather in memory by moving batches.
5. **C5. IFile slice materialization (runtime).** B3 above. Stream the slice
   in sub-packet-sized pieces, or lazily fault and reuse SHM volumes, rather
   than building one giant voidstar.
6. **C6. `from_voidstar` is serial on the calling thread.**
   - The read-ahead thread decodes the next sub-packet into SHM, but the copy
     into C++ objects (two mallocs per record) still runs on the caller.
   - It is most of the 0.6 s `rd`.
   - Fix: run the C++ decode on the ahead thread too, or walk element ranges in
     parallel, or offer a view type.
7. **C7. `std::as_const` on dead locals blocks moves (compiler).** Example:
   `caseInsensitive(std::as_const(h))` copies 2 KB per sequence into a
   by-value parameter.
8. **C8. `run_spans` spawns fresh threads per batch (parallel-cpp).**
   - For a trivial predicate, `-t 0` is slower than `-t 1`. `worker_count`
     calls `getenv` twice per batch.
   - A persistent pool fixes this.
   - The stream stages that do keep workers (`psfilterWith`/`psmapWith`) were
     **measured slower** in mosm (filter-none 3.67 vs 2.83 s, stat 2.16 vs
     1.48 s).
     - Refuted (2026-11-21, /work/plans/mosm-perf/03-pfilter-survivor-copies.md,
       B3): the explanation offered here was the sink count, but an EvenChunks
       build (12 sinks per batch instead of about 137) is just as slow. Part
       of the gap is copies: the stream stages copy every unit result into
       the sink and every survivor out of the batch (1.31 M mallocs each on
       gencode). About 1.5 CPU-s at `-t 0` remains unexplained. The
       `stat`/`psmapWith` case was not re-examined.
9. **C9. Per-element wrapper overhead (compiler).**
   - Each element runs about 5 try frames, frame push/pop pairs and 1-3
     `std::function` indirections, which block inlining.
   - Estimated 10-30 ns per element, small next to C1-C3.
10. **C10. Label semantics (docs).** `run@` ends when the last batch is queued,
    not written. A failed labeled call computes its time but never records it.

## 6. Changes made to mosm (performance only; no feature changes)

All are in the working tree, uncommitted, on top of the existing uncommitted
NamedSeq migration. `make test` passes. Full-data output is byte-identical to
the original build for `filter` (none, `-l/-s`, `-c`), `cstat -p`, `cstat -I
-c` and `stat -g`.

| change | file | measured effect (`-t 1`, inner stage) |
|---|---|---|
| Predicate built from plain values (`isNull lt \|\| size b > require lt`, `noComp \|\| ...`) instead of `ltf`/`stf` closures: no closure calls, no per-call vector copies (C2); the composition test is skipped when no `-c` is given (also fixes B2) | `lib/filter.loc` | filter-none 1.57 -> 0.39 s; filter-length 1.01 -> 0.22 s; wall -27% / -28% |
| `countIn` (stack histogram) replaces `charCount` (2 KB heap vector) plus a `std::bind` fold per sequence | `lib/src/mosm.hpp`, `lib/mosm.loc`, `lib/filter.loc` | filter-comp 1.36 -> 1.04 s; wall -19% |
| `seqHistBy ci` (named function, partially applied) replaces a guard-chosen `seqHist`/`seqHistCI` closure (a NamedSeq copy per sequence, C2) | `lib/stat.loc` | cstat-p 1.35 -> 1.07 s; wall -17% |
| `rd@pull` label for the read stage | `lib/filter.loc`, `lib/stat.loc`, `lib/*.yaml` | measurement only; a few us per batch |
| `bench/gold.cpp`, `bench/stages.sh` | `bench/` | the baseline and stage benchmark of section 2 |

`charCount` is now unused, but it is left in place because it is exported.

## 7. mosm changes not made (recommended, in priority order)

1. **Make `bench/stages.sh` (or an extension of `run.sh`) the headline
   benchmark.** Report wrapped FASTA.gz and FASTA.zst as the baselines, with
   input size and CPU time beside wall, and the one-line inputs as an
   ablation. Stop reading `-t 1` as single-threaded.
2. **`stat`: collect lengths, not `(header, length)`.** No `stat` render reads
   the header, and each one copies a 50-100 byte string per record into the
   temp-file gather (C4). Changing `seqLength` to return `U64` changes the
   handlers' types, not the CLI.
3. **`cut` on an IFile: chunk the slice.** Emit a slice in pieces of about one
   sub-packet, or use the stream path when `start` is 0 or small. This bounds
   memory (B3) until the runtime fixes C5.
4. **Default `--threads`.** For `filter -l/-s` and `stat`, `-t 0` costs more
   than it saves. Defaulting is a behavior choice, so this is left for you to
   decide.
5. **Do not switch to `psfilterWith`/`psmapWith` yet** (measured slower,
   C8).
6. **Bring the guards up to date.** Move `Makefile` and `bench/analyze.sh` from
   `ulimit -v` to memguard like `run.sh`. Refresh `bench/README.md` (record
   count, batch size, numbers).

## 8. SIMD kernels and smaller gathers (2026-11-12)

Changes, all in mosm (plan: /work/plans/mosm-simd/PLAN.md):

- `countIn` and `charHist` use SSE2 kernels (`lib/src/kernels.hpp`):
  8-bit lane counters, widened by psadbw at most every 255 blocks.
  - countIn: rules of up to 8 characters with at most 2 distinct
    multiplicities are counted by compare. Every other rule uses the old
    loop.
  - charHist: counts ACGT blocks by vector and other blocks bytewise. It
    falls back to the old loop at the 2nd impure block within the first 16.
- `stat` collects `[U64]` lengths, not `(header, length)` pairs.
- `cstat` collects one `CompBatch {lengths, counts}` per input batch, not
  one 2 KB histogram per sequence. Case folding is applied once per batch.
- `filter -c`: an empty sequence has fraction 0 (it was NaN, so it was
  dropped for every comparator).
- Text output is unchanged. `-f json` output of `stat` and `cstat` changes
  by ruling.

Correctness:
- `make test` runs the kernels against the old loops: 563k differential
  cases, on both the SSE2 and the forced-scalar path, also clean under
  ASan/UBSan. It also runs 38 render cases, including protein, mixed case,
  empty input and empty records.
- `bench/equal.sh`: OLD (1cd0cac) and NEW are byte-identical on 60
  command/thread/input combinations over full gencode and at.faa.

Kernel speed (`bench/kernels`, per-sequence calls, -O2, old and new
alternated):

| kernel | gencode (2.4 KB/seq) | at.faa (423 B/seq) |
|---|---|---|
| charHist | 3.4x | 0.99x |
| countIn GC / GGC / LIV | 4.1x / 2.8x / 3.9x | 2.3x / 1.8x / 2.0x |
| countIn, longer or multi-weight rules | 1.00x | 1.02-1.03x |

End to end (`bench/ab.sh`, OLD/NEW interleaved, 5 reps, medians). Load
was 4.8-19 (median 8.6) for the whole session, from work outside this
container. That breaks the plan's load <= 4 rule; the rule was waived
because the machine never went quiet. The -t 1 controls stayed within 1%.
The -t 0 controls drifted up to 9%, so -t 0 rows are indicative only. CPU
time is the primary figure.

| gencode | wall OLD -> NEW | cpu new/old | batch label OLD -> NEW | peak RSS |
|---|---|---|---|---|
| stat -t 1 | 2.7 -> 0.82 s | 0.75 | 0.090 -> 0.010 | 350 -> 154 MiB |
| cstat -s -t 1 | 26 -> 1.5 s | 0.30 | 1.35 -> 0.40 | 2867 -> 164 MiB |
| cstat -C -t 1 | 25 -> 2.0 s | 0.33 | 1.16 -> 0.49 | 2867 -> 164 MiB |
| cstat -p -t 1 | 1.9 -> 1.4 s | 0.83 | 1.06 -> 0.41 | same |
| filter -c -t 1 | 3.0 -> 2.3 s | 0.82 | 1.26 -> 0.51 | same |
| cstat -p -t 0 | 1.4 -> 1.6 s | 0.88 | 0.41 -> 0.38 | same |
| filter -c -t 0 | 2.4 -> 2.4 s | 0.87 | 0.60 -> 0.51 | same |

- at.faa: `cstat -s`/`-C` 1.3 -> 0.15 s (cpu 0.36-0.40, RSS 331 -> 125
  MiB); `stat` 0.20 -> 0.11 s. Other at.faa runs are mostly process start.
- Attribution: a build of NEW with the kernels forced scalar, against
  NEW, 3 reps.
  - Kernels alone: the -t 1 batch stage of `cstat` drops 1.15 -> 0.41 s,
    and of `filter -c` 1.29 -> 0.41 s.
  - At -t 0 the kernels save about 10% cpu and little wall time, because
    the batch stage is already parallel.
  - The rest of the `cstat -s`/`-C` and `stat` gains come from the smaller
    gather.
- OLD's `cstat -s` gather of 1.37 GB is spent in the runtime. strace -f -c
  of one OLD run, summed over threads:
  - madvise: 17 s over 2,826 calls (SHM volume pre-faulting, as in B3);
  - close: 13.7 s over 524 calls;
  - pwritev: 5.4 s;
  - fdatasync: 24 us.
  A runtime finding: a whole-list gather of a large list.

Reproduce:
```
make test
bench/equal.sh OLD_MOSM ./mosm bench/at.dat bench/gencode.v50.transcripts.dat
g++ -O2 -std=c++20 -o bench/kernels bench/kernels.cpp && bench/kernels data/gencode.v50.transcripts.fa 300
MOSM_AB_REPS=5 bench/ab.sh OLD_MOSM ./mosm bench/gencode.v50.transcripts.dat bench/at.dat
```

## Reproduce

```
bench/stages.sh                    # all stages, mosm vs gold, writes bench/stages.tsv
MOSM_BENCH_REPS=1 bench/stages.sh  # one repetition
bench/gold decomp FILE             # decompression only
bench/gold read FILE               # decompression + parse only
```
