# mosm: build, test, benchmark.
#
#   make build   build the mosm executable
#   make test    build, run every command on test/reads.fa, diff against test/exp.txt
#   make kernels-asan  the kernel tests under ASan and UBSan
#   make bench   run the benchmark suite (bench/run.sh) on the gencode FASTA
#   make analyze run the factor decomposition (bench/analyze.sh)
#   make clean   remove build products and test/bench output
#
# Every build and run is under a memory cap and a timeout: the compiler and
# the pools it generates are under development, and either can allocate
# without bound on a novel input.

EXE := mosm
SRC := main.loc
FIX := test/reads.fa
OBS := test/obs.txt
EXP := test/exp.txt
FASTA ?= data/gencode.v50.transcripts.fa

# The cap is on memory used, not address space: a pool reserves far more
# address space than it touches, so `ulimit -v` fails runs at random.
GUARD := /work/scripts/memguard -q -m 8192 -t 900 --
RUN := $(GUARD) ./$(EXE) --quiet

.PHONY: build test kernels kernels-asan psfilter bench analyze clean

build:
	$(GUARD) env GHCRTS=-M2g morloc make -o $(EXE) $(SRC)

# Every subcommand once through a file and once through stdin, plus every
# error path, so a change in the Try handling shows up as a diff. The stream
# file is rebuilt from the fixture each run; --quiet keeps the BENCH rows out.
# The byte-counting kernels are checked against plain loops first, once on
# their vector path and once forced onto the scalar one, and psfilterBatch
# against plain loops.
test: build kernels psfilter
	: > $(OBS)
	$(RUN) -f packet -z 3 convert $(FIX) > test/reads.dat
	$(RUN) -f packet -z 3 convert test/prot.fa > test/prot.dat
	$(RUN) -f packet -z 3 convert test/empty.fa > test/empty.dat
	$(RUN) -f packet -z 3 convert test/nothing.fa > test/nothing.dat
	$(RUN) -f packet -z 3 convert test/mixed.fa > test/mixed.dat
	echo '# cut 3'                       >> $(OBS); $(RUN) cut 3 test/reads.dat            >> $(OBS)
	echo '# cut 1:4:2 (stdin)'           >> $(OBS); $(RUN) cut 1:4:2 < test/reads.dat      >> $(OBS)
	echo '# cut 10:'                     >> $(OBS); $(RUN) cut 10: test/reads.dat          >> $(OBS)
	echo '# filter -l 1000 -s 2000'      >> $(OBS); $(RUN) filter -l 1000 -s 2000 test/reads.dat | grep '>' >> $(OBS)
	echo '# filter -c "GC > .45" -t 1'   >> $(OBS); $(RUN) filter -c 'GC > .45' -t 1 test/reads.dat | grep '>' >> $(OBS)
	echo '# filter -c "GC > .45" -t 0 (stdin)' >> $(OBS); $(RUN) filter -c 'GC > .45' < test/reads.dat | grep '>' >> $(OBS)
	echo '# stat'                        >> $(OBS); $(RUN) stat test/reads.dat             >> $(OBS)
	echo '# stat -g (stdin)'             >> $(OBS); $(RUN) stat -g < test/reads.dat        >> $(OBS)
	echo '# cstat -p'                    >> $(OBS); $(RUN) cstat -p test/reads.dat         >> $(OBS)
	echo '# cstat -I -c'                 >> $(OBS); $(RUN) cstat -I -c test/reads.dat      >> $(OBS)
	echo '# cstat -s -t 1'               >> $(OBS); $(RUN) cstat -s -t 1 test/reads.dat    >> $(OBS)
	echo '# convert (stdin) | cut 0'     >> $(OBS); $(RUN) -f packet convert < $(FIX) | $(RUN) cut 0 >> $(OBS)
	echo '# cut abc (bad index)'         >> $(OBS); $(RUN) cut abc test/reads.dat 2>&1 | head -2   >> $(OBS); true
	echo '# cut 1:x (bad slice)'         >> $(OBS); $(RUN) cut 1:x test/reads.dat 2>&1 | head -2   >> $(OBS); true
	echo '# cut 1:2:3:4 (too many parts)' >> $(OBS); $(RUN) cut 1:2:3:4 test/reads.dat 2>&1 | head -2 >> $(OBS); true
	echo '# filter -c "GC > 2"'          >> $(OBS); $(RUN) filter -c 'GC > 2' test/reads.dat 2>&1 | head -2 >> $(OBS); true
	echo '# filter -c "GC = .5"'         >> $(OBS); $(RUN) filter -c 'GC = .5' test/reads.dat 2>&1 | head -2 >> $(OBS); true
	echo '# filter -c "GC"'              >> $(OBS); $(RUN) filter -c 'GC' test/reads.dat 2>&1 | head -2 >> $(OBS); true
	echo '# stat on a raw FASTA'         >> $(OBS); $(RUN) stat $(FIX) 2>&1 | head -1 >> $(OBS); true
	echo '# stat -G'                     >> $(OBS); $(RUN) stat -G test/reads.dat          >> $(OBS)
	echo '# cstat -C'                    >> $(OBS); $(RUN) cstat -C test/reads.dat         >> $(OBS)
	echo '# cstat -C -I -t 1'            >> $(OBS); $(RUN) cstat -C -I -t 1 test/reads.dat >> $(OBS)
	echo '# filter -c "GGC > .7"'        >> $(OBS); $(RUN) filter -c 'GGC > .7' test/reads.dat | grep '>' >> $(OBS)
	echo '# filter -c "ATNRYKMBVD > .55"' >> $(OBS); $(RUN) filter -c 'ATNRYKMBVD > .55' test/reads.dat | grep '>' >> $(OBS)
	echo '# cstat -p (protein)'          >> $(OBS); $(RUN) cstat -p test/prot.dat          >> $(OBS)
	echo '# cstat -C (protein)'          >> $(OBS); $(RUN) cstat -C test/prot.dat          >> $(OBS)
	echo '# filter -c "LIV > .25" (protein)' >> $(OBS); $(RUN) filter -c 'LIV > .25' test/prot.dat | grep '>' >> $(OBS)
	echo '# stat (empty input)'          >> $(OBS); $(RUN) stat test/nothing.dat           >> $(OBS)
	echo '# cstat -C (empty input)'      >> $(OBS); $(RUN) cstat -C test/nothing.dat       >> $(OBS)
	echo '# filter -c "GC < .5" (empty record)' >> $(OBS); $(RUN) filter -c 'GC < .5' test/empty.dat >> $(OBS)
	echo '# stat (empty record)'         >> $(OBS); $(RUN) stat test/empty.dat             >> $(OBS)
	echo '# stat -f json'                >> $(OBS); $(RUN) -f json stat test/reads.dat     >> $(OBS)
	echo '# cstat -f json (empty record)' >> $(OBS); $(RUN) -f json cstat test/empty.dat  >> $(OBS)
	echo '# cstat -c (mixed case)'      >> $(OBS); $(RUN) cstat -c test/mixed.dat         >> $(OBS)
	echo '# cstat -I -c (mixed case)'   >> $(OBS); $(RUN) cstat -I -c test/mixed.dat      >> $(OBS)
	echo '# cstat -C (mixed case)'      >> $(OBS); $(RUN) cstat -C test/mixed.dat         >> $(OBS)
	echo '# cstat -I -C -t 1 (mixed case)' >> $(OBS); $(RUN) cstat -I -C -t 1 test/mixed.dat >> $(OBS)
	echo '# filter -c "gc > .2" (mixed case)' >> $(OBS); $(RUN) filter -c 'gc > .2' test/mixed.dat | grep '>' >> $(OBS)
	echo '# filter -c "GC > .45" -t 1, whole output' >> $(OBS); $(RUN) filter -c 'GC > .45' -t 1 test/reads.dat | sha256sum >> $(OBS)
	diff -u $(EXP) $(OBS)

KERNELS := test/kernels.sse2 test/kernels.scalar
PSFILTER := test/psfilter
ASAN := -fsanitize=address,undefined -fno-sanitize-recover=all

kernels: $(KERNELS)
	for k in $(KERNELS); do $(GUARD) ./$$k || exit 1; done

test/kernels.sse2: test/kernels.cpp lib/src/kernels.hpp
	$(CXX) -O2 -std=c++20 -Wall -Wextra -o $@ $<

test/kernels.scalar: test/kernels.cpp lib/src/kernels.hpp
	$(CXX) -O2 -std=c++20 -Wall -Wextra -DMOSM_FORCE_SCALAR -o $@ $<

psfilter: $(PSFILTER)
	$(GUARD) ./$(PSFILTER)

test/psfilter: test/psfilter.cpp lib/src/mosm.hpp
	$(CXX) -O2 -std=c++20 -Wall -Wextra -o $@ $<

# The kernels once more under ASan and UBSan, on both paths.
kernels-asan: test/kernels.cpp lib/src/kernels.hpp
	$(CXX) -O1 -g -std=c++20 -Wall -Wextra $(ASAN) -o test/kernels.asan.sse2 $<
	$(CXX) -O1 -g -std=c++20 -Wall -Wextra $(ASAN) -DMOSM_FORCE_SCALAR -o test/kernels.asan.scalar $<
	for k in test/kernels.asan.sse2 test/kernels.asan.scalar; do $(GUARD) ./$$k || exit 1; done

bench: build
	bench/run.sh $(FASTA)

analyze: build
	bench/analyze.sh $(FASTA)

clean:
	rm -rf $(EXE) $(EXE)-build $(OBS) test/*.dat $(KERNELS) test/kernels.asan.* $(PSFILTER)
	rm -f bench/*.dat bench/last.err bench/run.log bench/analyze.log bench/out.fa
