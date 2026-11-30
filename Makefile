# cmafft: single-binary MAFFT
#
# -ffp-contract=off keeps floating point results independent of the target
# CPU (no fused multiply-add), so output stays identical to upstream MAFFT.

CC      ?= gcc
CFLAGS  ?= -O3
# Upstream-derived files are built without extra warnings until they are
# refactored; new modules are built with -Wall -Wextra.
LEGACY  = $(filter-out src/cli.c src/seqio.c,$(SRC))
MYCFLAGS = -std=c99 -ffp-contract=off -Denablemultithread $(CFLAGS)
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

$(BUILD)/obj/cli.o $(BUILD)/obj/seqio.o: $(BUILD)/obj/%.o: src/%.c src/seqio.h
	@mkdir -p $(dir $@)
	$(CC) $(NEWFLAGS) -c -o $@ $<

test: $(BUILD)/cmafft
	tests/run_tests.sh -k "$$(cat tests/m1_cases)" $(BUILD)/cmafft

test-all: $(BUILD)/cmafft
	tests/run_tests.sh $(BUILD)/cmafft

clean:
	rm -rf $(BUILD)/obj $(BUILD)/cmafft

.PHONY: all test test-all clean
