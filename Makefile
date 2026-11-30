# cmafft: single-binary MAFFT
#
# -ffp-contract=off keeps floating point results independent of the target
# CPU (no fused multiply-add), so output stays identical to upstream MAFFT.

CC      ?= gcc
CFLAGS  ?= -O3
# Upstream-derived files are built without extra warnings until they are
# refactored; new modules are built with -Wall -Wextra.
NEW     = cli seqio scoring matrices kmer tree halfmtx progressive
MYCFLAGS = -std=c99 -ffp-contract=off $(CFLAGS)
NEWFLAGS = -std=gnu99 -ffp-contract=off -Wall -Wextra $(CFLAGS)
LDLIBS  = -lm -lpthread

BUILD   = build
SRC     = $(wildcard src/*.c)
# JTT.c and blosum.c are #included by constants.c
SRC    := $(filter-out src/JTT.c src/blosum.c,$(SRC))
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

# differential tests: new modules vs. legacy code, linked together
UNIT    = $(patsubst tests/unit/%.c,$(BUILD)/unit/%,$(wildcard tests/unit/*.c))
$(BUILD)/unit/%: tests/unit/%.c $(OBJ)
	@mkdir -p $(dir $@)
	$(CC) -std=gnu99 -ffp-contract=off -w $(CFLAGS) -o $@ $< $(filter-out $(BUILD)/obj/cli.o,$(OBJ)) $(LDLIBS)

unit: $(UNIT)
	@for t in $(UNIT); do $$t 2>/dev/null | tail -1 || exit 1; done

clean:
	rm -rf $(BUILD)/obj $(BUILD)/cmafft

.PHONY: all test test-all unit clean
