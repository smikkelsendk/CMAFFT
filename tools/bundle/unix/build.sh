#!/bin/sh
# Build cmafft here (macOS: needs the Xcode command line tools,
# `xcode-select --install`; any Unix with a C99 compiler and pthreads).
# -ffp-contract=off is required: fused multiply-add (the default on ARM)
# changes floating point results and so the alignments.
set -e
cd "$(dirname "$0")"
CC=${CC:-cc}
echo "$CC $(uname -s) $(uname -m)"
$CC -O3 -std=gnu99 -ffp-contract=off -o cmafft src/*.c -lm -lpthread
echo "built ./cmafft"
