SHELL   = /bin/bash
# cmafft: single-binary MAFFT
#
# -ffp-contract=off keeps floating point results independent of the target
# CPU (no fused multiply-add), so output stays identical to upstream MAFFT.

CC      ?= gcc
CFLAGS  ?= -O3
# Upstream-derived files are built without extra warnings until they are
# refactored; new modules are built with -Wall -Wextra.
NEW     = cli seqio scoring matrices kmer tree halfmtx progressive dpalign fftalign
MYCFLAGS = -std=c99 -ffp-contract=off $(CFLAGS)
NEWFLAGS = -std=gnu99 -ffp-contract=off -Wall -Wextra $(CFLAGS)
LDLIBS  = -lm -lpthread

BUILD   = build
SRC     = $(wildcard src/*.c)
OBJ     = $(SRC:src/%.c=$(BUILD)/obj/%.o)

all: $(BUILD)/cmafft

$(BUILD)/cmafft: $(OBJ)
	$(CC) -o $@ $(OBJ) $(LDFLAGS) $(LDLIBS)

$(BUILD)/obj/%.o: src/%.c src/*.h
	@mkdir -p $(dir $@)
	$(CC) $(MYCFLAGS) -c -o $@ $<

$(NEW:%=$(BUILD)/obj/%.o): $(BUILD)/obj/%.o: src/%.c src/*.h
	@mkdir -p $(dir $@)
	$(CC) $(NEWFLAGS) -c -o $@ $<

test: $(BUILD)/cmafft
	tests/run_tests.sh -k "$$(cat tests/m1_cases)" $(BUILD)/cmafft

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
$(BUILD)/unit/diff_align11: tests/unit/diff_align11.c $(UPOBJ) $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o $(BUILD)/obj/dpalign.o $(BUILD)/obj/fftalign.o
	@mkdir -p $(dir $@)
	@$(CC) -std=gnu99 -ffp-contract=off -w -Denablemultithread -I$(UPSTREAM) $(CFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/unit/diff_profile: tests/unit/diff_profile.c $(UPOBJ) $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o $(BUILD)/obj/dpalign.o $(BUILD)/obj/fftalign.o
	@mkdir -p $(dir $@)
	@$(CC) -std=gnu99 -ffp-contract=off -w -Denablemultithread -I$(UPSTREAM) $(CFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/unit/diff_falign: tests/unit/diff_falign.c $(UPOBJ) $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o $(BUILD)/obj/dpalign.o $(BUILD)/obj/fftalign.o
	@mkdir -p $(dir $@)
	@$(CC) -std=gnu99 -ffp-contract=off -w -Denablemultithread -I$(UPSTREAM) $(CFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/unit/diff_scoring: tests/unit/diff_scoring.c $(UPOBJ) $(BUILD)/obj/scoring.o $(BUILD)/obj/matrices.o
	@mkdir -p $(dir $@)
	@$(CC) -std=gnu99 -ffp-contract=off -w -Denablemultithread -I$(UPSTREAM) $(CFLAGS) -o $@ $^ $(LDLIBS)

unit: $(UNIT)
	@for t in $(UNIT); do $$t 2>/dev/null | tail -1; [ $${PIPESTATUS[0]} = 0 ] || exit 1; done

# everything: regression cases, differential tests, 200 random cases
check: $(BUILD)/cmafft
	$(MAKE) --no-print-directory test
	$(MAKE) --no-print-directory unit
	python3 -I tools/fuzz_compare.py -n 200 -s $$RANDOM

clean:
	rm -rf $(BUILD)/obj $(BUILD)/cmafft

.PHONY: all test test-all unit check clean
