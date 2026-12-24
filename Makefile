SHELL   = /bin/bash
# cmafft: single-binary MAFFT
#
# -ffp-contract=off keeps floating point results independent of the target
# CPU (no fused multiply-add), so output stays identical to upstream MAFFT.

CC      ?= gcc
CFLAGS  ?= -O3
MODULES = cli parallel sort seqio alphabet direction add merge scoring matrices kmer tree halfmtx spscore progressive dpalign fftalign msalign refine localhom pairwise tbfast addsingle parttree
MYCFLAGS = -std=gnu99 -ffp-contract=off -Wall -Wextra $(CFLAGS)
LDLIBS  = -lm -lpthread

# Windows (MinGW-w64, UCRT runtime): C99 printf/scanf (correctly rounded,
# as glibc; the constraint and distance tables round-trip through text),
# a static binary, and Linux's 8 MiB main-thread stack.
WINFLAGS = -D__USE_MINGW_ANSI_STDIO=1
WINLDFLAGS = -static -Wl,--stack,8388608
ifeq ($(OS),Windows_NT)
MYCFLAGS += $(WINFLAGS)
LDFLAGS += $(WINLDFLAGS)
endif

BUILD   = build
SRC     = $(MODULES:%=src/%.c)
OBJ     = $(SRC:src/%.c=$(BUILD)/obj/%.o)

all: $(BUILD)/cmafft

$(BUILD)/cmafft: $(OBJ)
	$(CC) -o $@ $(OBJ) $(LDFLAGS) $(LDLIBS)

$(BUILD)/obj/%.o: src/%.c src/*.h
	@mkdir -p $(dir $@)
	$(CC) $(MYCFLAGS) -c -o $@ $<

# cross-build for Windows from Linux (Fedora: ucrt64-gcc; MSYS2 UCRT64
# natively: plain `make`)
WINCC ?= x86_64-w64-mingw32ucrt-gcc
windows: $(BUILD)/win/cmafft.exe
$(BUILD)/win/cmafft.exe: $(SRC) src/*.h
	@mkdir -p $(dir $@)
	$(WINCC) $(MYCFLAGS) $(WINFLAGS) -o $@ $(SRC) $(WINLDFLAGS) $(LDLIBS)

# standalone test packages for Windows (zip, with cmafft.exe) and macOS
# (tar.gz, source + build script); see tools/mkbundle.py
bundles:
	python3 -I tools/mkbundle.py

test: $(BUILD)/cmafft
	tests/run_tests.sh -k "$$(cat tests/supported_cases)" $(BUILD)/cmafft

test-all: $(BUILD)/cmafft
	tests/run_tests.sh $(BUILD)/cmafft

# Differential tests: new modules vs. the pristine upstream code in
# mafft-upstream/core (built here with upstream's own flags).
UPSTREAM = mafft-upstream/core
UPOBJ   = $(patsubst %,$(BUILD)/upstream/%.o,mtxutl io mltaln9 tddis constants partSalignmm Lalignmm rna \
          Salignmm Dalignmm Falign Falign_localhom Galign11 Lalign11 genalign11 SAalignmm MSalignmm \
          defs fft fftFunctions addfunctions)
$(BUILD)/upstream/%.o: $(UPSTREAM)/%.c
	@mkdir -p $(dir $@)
	$(CC) -O3 -std=c99 -Denablemultithread -w -c -o $@ $<

UNIT    = $(patsubst tests/unit/%.c,$(BUILD)/unit/%,$(wildcard tests/unit/*.c))
$(BUILD)/unit/diff_align11: tests/unit/diff_align11.c $(UPOBJ) $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o $(BUILD)/obj/dpalign.o $(BUILD)/obj/fftalign.o $(BUILD)/obj/msalign.o
	@mkdir -p $(dir $@)
	@$(CC) -std=gnu99 -ffp-contract=off -w -Denablemultithread -I$(UPSTREAM) $(CFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/unit/diff_profile: tests/unit/diff_profile.c $(UPOBJ) $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o $(BUILD)/obj/dpalign.o $(BUILD)/obj/fftalign.o $(BUILD)/obj/msalign.o
	@mkdir -p $(dir $@)
	@$(CC) -std=gnu99 -ffp-contract=off -w -Denablemultithread -I$(UPSTREAM) $(CFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/unit/diff_falign: tests/unit/diff_falign.c $(UPOBJ) $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o $(BUILD)/obj/dpalign.o $(BUILD)/obj/fftalign.o $(BUILD)/obj/msalign.o
	@mkdir -p $(dir $@)
	@$(CC) -std=gnu99 -ffp-contract=off -w -Denablemultithread -I$(UPSTREAM) $(CFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/unit/diff_scoring: tests/unit/diff_scoring.c $(UPOBJ) $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o
	@mkdir -p $(dir $@)
	@$(CC) -std=gnu99 -ffp-contract=off -w -Denablemultithread -I$(UPSTREAM) $(CFLAGS) -o $@ $^ $(LDLIBS)

# self_*: cmafft's own code against reference loops (no upstream objects)
$(BUILD)/unit/self_spscore: tests/unit/self_spscore.c $(BUILD)/obj/spscore.o $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o $(BUILD)/obj/alphabet.o
	@mkdir -p $(dir $@)
	@$(CC) $(MYCFLAGS) -Isrc -o $@ $^ $(LDLIBS)

$(BUILD)/unit/self_tree: tests/unit/self_tree.c $(BUILD)/obj/tree.o $(BUILD)/obj/halfmtx.o $(BUILD)/obj/parallel.o
	@mkdir -p $(dir $@)
	@$(CC) $(MYCFLAGS) -Wno-unused-function -Isrc -o $@ $^ $(LDLIBS)

unit: $(UNIT)
	@for t in $(UNIT); do $$t 2>/dev/null | tail -1; [ $${PIPESTATUS[0]} = 0 ] || exit 1; done

# Two test levels (see docs/PLAN.md, "Testing levels").
#
# quick: the inner loop while implementing.  Regression cases matching
# QUICKK (all by default), then QUICKN fuzz cases with fixed seeds for each
# set in QUICKSETS (upstream's outputs are cached in build/fuzz_cache/, so
# only cmafft runs after the first time; cases over QUICKMAX residues are
# skipped, the long tail of big refinement cases), one set threaded.  Narrow it to
# the feature at hand, e.g.  make quick QUICKSETS=m4add QUICKK=add
QUICKSETS ?= m1 m2 m3 m3gap m4add m4frag m4dir m4any m4auto m5 m8large m8retree m8treeout m8aamatrix m8addpair m8fragpair m8mapout m10merge m10largeadd m10unalign m11profile m11profilepair
QUICKN ?= 30
QUICKK ?= .
QUICKMAX ?= 20000
quick: $(BUILD)/cmafft
	tests/run_tests.sh -k '$(QUICKK)' $(BUILD)/cmafft
	for s in $(QUICKSETS); do python3 -I tools/fuzz_compare.py -n $(QUICKN) -s 1 --options $$s --max-size $(QUICKMAX) || exit 1; done
	python3 -I tools/fuzz_compare.py -n $(QUICKN) -s 1 --options $(firstword $(QUICKSETS)) --thread 4 --max-size $(QUICKMAX)

# gate: once per set of features / optimisations, before calling it done.
gate: check realcheck

# everything but real data: regression cases, differential tests, random cases
check: $(BUILD)/cmafft
	$(MAKE) --no-print-directory test
	$(MAKE) --no-print-directory unit
	python3 -I tools/fuzz_compare.py -n 100 -s $$RANDOM && python3 -I tools/fuzz_compare.py -n 100 -s $$RANDOM --options m2 && python3 -I tools/fuzz_compare.py -n 100 -s $$RANDOM --options m3
	for s in m4add m4frag m4dir m4any m4auto m5 m8large m8retree m8treeout m8aamatrix m8addpair m8fragpair m8mapout m10merge m10largeadd m10unalign; do python3 -I tools/fuzz_compare.py -n 50 -s $$RANDOM --options $$s || exit 1; done
	for s in m1 m2 m3 m4add m5 m8large m8addpair m8fragpair m10merge; do python3 -I tools/fuzz_compare.py -n 50 -s $$RANDOM --options $$s --thread 4 || exit 1; done

# Real data (M7): BAliBASE 3 x all modes, byte identity with upstream at
# cmafft --thread 0 and 4.  Needs `python3 -I tools/realbench.py fetch`
# once; upstream outputs are cached in bench/out/ref/.
REALJOBS ?= 16
realcheck: $(BUILD)/cmafft
	python3 -I tools/realbench.py run --suite balibase --threads 0,4 --no-time -j $(REALJOBS)

# ---- WebAssembly (make web; needs Emscripten: source ~/emsdk/emsdk_env.sh) --
# The same sources, for the page in web/ (see web/README.md):
#   web/cmafft-st.{js,wasm}  single thread, runs anywhere
#   web/cmafft-mt.{js,wasm}  pthreads; needs a cross-origin isolated page
#                            (tools/serve.py)
#   web/version.js           the CMAFFT revision, for the page
# -ffp-contract=off as above; 8 MiB stack, as on Linux.
EMCC    ?= emcc
WFLAGS  = -O3 -msimd128 -std=gnu99 -ffp-contract=off -w
WLDFLAGS = -sMODULARIZE=1 -sEXPORT_NAME=createCmafft -sINVOKE_RUN=0 \
          -sEXIT_RUNTIME=1 -sFORCE_FILESYSTEM=1 \
          -sEXPORTED_RUNTIME_METHODS=callMain,FS \
          -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=4GB -sSTACK_SIZE=8MB \
          -sENVIRONMENT=web,worker,node -lm

# Threads: main() runs on a thread of its own (PROXY_TO_PTHREAD), so the
# runtime's thread stays free to serve the other threads' writes to stderr
# (otherwise every progress message waits for it, and the threads queue up
# on the stderr lock).  The pool of workers is created before main() runs (a
# thread that starts while its creator blocks in pthread_join would never
# get a worker); the page sizes it through Module.cmafftThreads.  mimalloc
# instead of dlmalloc's single lock.
WMTFLAGS = -pthread -sPROXY_TO_PTHREAD -sMALLOC=mimalloc \
          -sPTHREAD_POOL_SIZE='(Module.cmafftThreads||1)+1' -sINITIAL_MEMORY=64MB

web: web/cmafft-st.js web/cmafft-mt.js web/version.js

web/cmafft-st.js: $(SRC) $(wildcard src/*.h) Makefile
	$(EMCC) $(WFLAGS) $(SRC) -o $@ $(WLDFLAGS)

web/cmafft-mt.js: $(SRC) $(wildcard src/*.h) Makefile
	$(EMCC) $(WFLAGS) $(SRC) -o $@ $(WLDFLAGS) $(WMTFLAGS)

# What the page says it was built from: git describe ("v7.526-6", or
# "v7.526-6-3-gabc1234" past it, "-dirty" with local changes), commit, date,
# GitHub page and Emscripten version.  Rewritten only when it changes.
# REPO_URL: the remote as a web address (no user name, no .git, ssh form
# rewritten).
REPO_URL = $(shell git remote get-url origin 2>/dev/null | sed -E 's|^git@github.com:|https://github.com/|; s|://[^@/]+@|://|; s|[.]git$$||')
web/version.js: FORCE
	@mkdir -p $(BUILD)
	@{ printf '/* generated by make web: the CMAFFT source this build is made from */\n'; \
	  printf 'window.CMAFFT_BUILD = {\n'; \
	  printf '\trevision: "%s",\n' "$$(git describe --tags --always --dirty 2>/dev/null || echo unknown)"; \
	  printf '\tcommit: "%s",\n' "$$(git rev-parse HEAD 2>/dev/null)"; \
	  printf '\tdate: "%s",\n' "$$(git log -1 --format=%cs 2>/dev/null)"; \
	  printf '\trepo: "%s",\n' "$(or $(REPO_URL),https://github.com/smikkelsendk/CMAFFT)"; \
	  printf '\temscripten: "%s",\n' "$$($(EMCC) -dumpversion)"; \
	  printf '};\n'; } > $(BUILD)/version.js
	@cmp -s $(BUILD)/version.js $@ || cp $(BUILD)/version.js $@

# the regression corpus through both web builds, in node
test-web: web
	node tests/web_run.mjs --build st
	node tests/web_run.mjs --build mt --threads 4

serve: web
	python3 -I tools/serve.py web

clean:
	rm -rf $(BUILD)/obj $(BUILD)/cmafft web/cmafft-st.js web/cmafft-st.wasm web/cmafft-mt.js web/cmafft-mt.wasm web/version.js

.PHONY: all windows bundles test test-all unit quick gate check realcheck web test-web serve clean FORCE
