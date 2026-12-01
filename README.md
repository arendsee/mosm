# mosm - MOrloc Sequence Manipulator

mosm is a fast CLI tool and library for simple biological sequence
manipulation. It is inspired by [smof](https://github.com/incertae-sedis/smof);
I suite of tools for UNIX-style interaction with FASTA files. `mosm` loosely
reimplements `smof` with much better performance using
[morloc](https://github.com/morloc-project/morloc).

`mosm` is not yet intended to serve as a stable CLI production tool. Rather it
designed to demo the Morloc language approach to CLI design.

## Installation

``` console
$ curl -fsSL https://morloc.io/install.sh | sh
$ mim new     # build a morloc environment
$ mim shell   # enter the environment shell
(morloc) $ morloc make -o mosm main.loc
(morloc) $ ./mosm -h
```

## `mosm convert` and the Morloc data system

The `convert` subcommand transforms data from conventional bioinformatics file
types into the `voidstar` files that Morloc natively understands. These files
are serialized, self-describing, language-agnostic data structures that can be
efficiently compressed, randomly accessed in constant time, and streamed.

The general Morloc approach in any bioinformatics setting would be to touch
bespoke file formats -- FASTA, GFF, BAM, etc -- only when required and only at
the input boundaries of an analysis. These formats are familiar to many
researchers and some are designed to be human readable. So many `mosm`
subcommands by default transform their data to FASTA. These formats, though, are
a poor choices where performance, correctness and reproducibility matter (I've
written extensively about this topic elsewhere).

For demonstration purposes, we start with the human transcriptome as a ~1.5GiB FASTA
file. We then convert this into a Morloc `voidstar` packet. This operation reads
the gzipped data, validates it, indexes it, and writes it into the compressed `voidstar`
format.

```console
$ GIN="data/gencode.v50.transcripts.fa"
$ MOUT="gencode.v50.transcripts.dat"
$ time ./mosm -f packet -z 3 convert ${GIN}.gz > $MOUT
real 0m3.845s
user 0m13.751s
sys  0m1.824s
```

Starting from uncompressed FASTA is about a second faster

```console
$ time ./mosm -f packet -z 3 convert $GIN > $MOUT
real 0m2.200s
user 0m12.679s
sys  0m2.012s
```

For a performance comparison, the time required to just compress the FASTA file
using gzip is ~74s:

```console
$ time gzip $GIN
real 1m14.228s
user 1m13.613s
sys  0m0.604s
```

Even though Morloc is doing more work than `gzip` (validating, indexing, and
marshalling to C data structures), it runs 30X faster than simple `gzip`. This
is partly because Morloc parallelizes compression (using 7 cores on my test
system) and partly because Morloc is using a faster algorithm (ZStandard). There
are parallelized alternatives to gzip that offer more comparable speed. However,
decompression is typically handled independently by each tool, which means
moving to a faster parallelism scheme would require changes to many tool with
different owners. Further, moving to a better algorithm would require all
downstream tools to add new dependencies and formatting detection support. So in
practice, the bioinformatics ecosystem is locked to the zlib algorithm and only
has spotty support for parallelism.

Note that the Morloc `convert` function does not directly touch compression at
all. Rather compression is handled entirely by the Morloc runtime. This is
something that all Morloc programs get for free. So if the runtime gains a new
compression algorithm or faster parallelization, all programs implemented in
Morloc automatically gain support on update.

In general, Morloc compression at level 3 has a similar compression ratio to GNU
gzip with default settings. However, Morloc can achieve much better compression
than gzipped FASTA. The reason is that FASTA format wraps the DNA sequence into
lines (60 characters, for our dataset). This introduces an extra newline
character, but more importantly it breaks up the long identical patterns the
zstd algorithm would capture and unify. These disruptions are particularly
damaging in files like the human transcriptome, where there are many long
stretches of identity across isoforms.

For our example dataset, Morloc compression is more than 2X better than gzip:

```
$ ls -sh *
1.5G gencode.v50.transcripts.fa
206M gencode.v50.transcripts.fa.gz
96M  gencode.v50.transcripts.dat
```


## `mosm cut` and random access into compressed data

The `cut` subcommand offers Pythonic slice syntax over elements in the sequence
file.

```
$ time ./mosm cut 100000 $MOUT
>ENST00000917604.2|ENSG00000196290.19|OTTHUMG00000154588.5|-|NIF3L1-223|NIF3L1|3375|protein_coding|
ACGCAG...ATACTGACATG

real 0m0.036s
user 0m0.015s
sys  0m0.028s
```

The Morloc `voidstar` format partitions data into compressed blocks or one or
more elements (usually a few megabytes in size). The format stores an index so
that a quick binary search can find the partition(s) that contain the requested
elements. Then just these partitions can be decompressed. This allows random
access into the data with runtime that is dependent only on the size of the
slice, not the size of the full data. All the mechanics of searching a
decompressing data, and of memory mapping and streaming, is handled by the
Morloc runtime.

Larger sections may be extracted as well:

```
time ./mosm cut "100000:105005" $MOUT | grep -c '>'
5005

real 0m0.093s
user 0m0.026s
sys  0m0.086s
```

Morloc programs may also be piped into each other

```
time ./mosm -f packet -z 3 cut 100000:105005 $MOUT | ./mosm stat
nseq:      5005
nchars:    14065698
5sum:      57 717 1705 3366 22265
mean(sd):  2810 (3416)
N50:       4692

real 0m0.128s
user 0m0.121s
sys  0m0.146s
```

The extra `-f packet -z 3` arguments are required here since `mosm` would by
default write FASTA. The `mosm` Morloc code specifically adds the FASTA
converter as the default output handler for `cut` and many of the other
subcommands. Without these handlers, the default output would be JSON. For many
programs, structured data output in JSON is natural and works well with tooling
like `jq` or in HTTP APIs. But for `mosm`, JSON is almost never the desired
output, so Morloc CLI chains will usually need to call `-f packaet -z 3` to
specify the binary output.

The `-z 3` is actually not necessary. Without it, the data is not
compressed. But IO overhead of the larger files is actually greater than the
cost of decompression, so `-z 3` decreases runtime.

Piping Morloc programs together on the shell, though, is not usually the right
choice. If you are building anything non-trivial, you do better to use `mosm` as
a Morloc module. Then you can directly compose the exported functions and there
will be zero over-head cost between calls -- Morloc will pass native
data structures by reference.

## `mosm cstat` and parallel computation over compressed data

The `stat` and `cstat` subcommands summarize the lengths of sequences (`stat`)
or the character-wise content of the sequences (`cstat`).

Morloc is also fast at decompression. The `mosm stat -p` command operates on the
compressed Morloc data, reads every entry, and counts the characters.

```
$ time ./mosm cstat -p $MOUT
A   0.2622
T   0.2524
G   0.2462
C   0.2391
N   0.0001
real   0m0.699s
user   0m1.845s
sys    0m0.193s
```

It does this in a fraction of the time it takes gzip to just decompress the
file.

```
$ time gunzip gencode.v50.transcripts.fa.gz 
time gunzip gencode.v50.transcripts.fa.gz 
real 0m5.388s
user 0m4.313s
sys  0m1.005s
```

This is not exactly a fair comparison, since it is writing the full 1.5GB file
to disk. However, creating temporary uncompressed files is not an uncommon idiom
in bioinformatics.

A fairer comparison is to just decompress the file and dump the output:

```
$ time zcat gencode.v50.transcripts.fa.gz > /dev/null
real  0m4.327s
user  0m4.294s
sys   0m0.029s
```

Morloc is still 6 times faster. This is due to both the greater performance of
zstd and extensive parallelization optimizations in the Morloc runtime.

Another comparison is to a simple one character grep search:

```
$ time grep -c "A" gencode.v50.transcripts.fa 
z@95e5acf99bbd:/work/data$ time grep -c "A" gencode.v50.transcripts.fa 
25335595
real 0m0.787s
user 0m0.641s
sys  0m0.147s
```

This shows the time it takes for a standard C program on my hardware to iterate
through the uncompressed file looking and look at every character.


`mosm cstat` can instead read from STDIN, but this is significantly slower:

```
$ time ./mosm cstat -p < $MOUT
A  0.2622
T  0.2524
G  0.2462
C  0.2391
N  0.0001

real 0m1.257s
user 0m2.209s
sys  0m0.241s
```

The reason is that when `mosm` reads from a Morloc `voidstar` file, it can parse
the file footer, access the data indices, and then cleanly partition the file
and send each to a working in parallel. When instead the data is piped into
`mosm` as a stream, `mosm` must collect batches serially and dispatch them in
order to the workers -- this means more waiting and less efficient division of
labor.
