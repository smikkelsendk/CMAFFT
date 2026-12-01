SHELL   = /bin/bash
# cmafft: single-binary MAFFT
#
# -ffp-contract=off keeps floating point results independent of the target
# CPU (no fused multiply-add), so output stays identical to upstream MAFFT.

CC      ?= gcc
CFLAGS  ?= -O3
MODULES = cli parallel seqio alphabet direction add scoring matrices kmer tree halfmtx spscore progressive dpalign fftalign msalign refine localhom pairwise tbfast addsingle parttree
MYCFLAGS = -std=gnu99 -ffp-contract=off -Wall -Wextra $(CFLAGS)
LDLIBS  = -lm -lpthread

BUILD   = build
SRC     = $(MODULES:%=src/%.c)
OBJ     = $(SRC:src/%.c=$(BUILD)/obj/%.o)

all: $(BUILD)/cmafft

$(BUILD)/cmafft: $(OBJ)
	$(CC) -o $@ $(OBJ) $(LDFLAGS) $(LDLIBS)

$(BUILD)/obj/%.o: src/%.c src/*.h
	@mkdir -p $(dir $@)
	$(CC) $(MYCFLAGS) -c -o $@ $<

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

unit: $(UNIT)
	@for t in $(UNIT); do $$t 2>/dev/null | tail -1; [ $${PIPESTATUS[0]} = 0 ] || exit 1; done

# everything: regression cases, differential tests, 300 random cases
check: $(BUILD)/cmafft
	$(MAKE) --no-print-directory test
	$(MAKE) --no-print-directory unit
	python3 -I tools/fuzz_compare.py -n 100 -s $$RANDOM && python3 -I tools/fuzz_compare.py -n 100 -s $$RANDOM --options m2 && python3 -I tools/fuzz_compare.py -n 100 -s $$RANDOM --options m3
	for s in m4add m4frag m4dir m4any m4auto m5; do python3 -I tools/fuzz_compare.py -n 50 -s $$RANDOM --options $$s || exit 1; done
	for s in m1 m2 m3 m4add m5; do python3 -I tools/fuzz_compare.py -n 50 -s $$RANDOM --options $$s --thread 4 || exit 1; done

clean:
	rm -rf $(BUILD)/obj $(BUILD)/cmafft

.PHONY: all test test-all unit check clean
