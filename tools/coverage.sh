#!/usr/bin/env bash
# Build a gcov-instrumented copy of upstream MAFFT, run the regression corpus
# through it, and print which functions are actually executed.
#
#   tools/coverage.sh [WORKDIR]      (default: build/coverage)
#
# Output: WORKDIR/functions.tsv  file, function, %lines run, lines
set -eu
export LC_ALL=C
root=$(cd "$(dirname "$0")/.." && pwd)
work=${1:-$root/build/coverage}
rm -rf "$work"
mkdir -p "$work/scripts" "$work/binaries"
cp -r "$root/mafft-upstream/core" "$work/"
cd "$work/core"
make clean >/dev/null 2>&1 || true
make -j"$(nproc)" CFLAGS="-O0 -g --coverage" LIBS="-lm -lpthread --coverage" \
	PREFIX="$work/inst" >"$work/build.log" 2>&1
make PREFIX="$work/inst" install >>"$work/build.log" 2>&1
find . -name '*.gcda' -delete

# -j 1: avoid concurrent .gcda updates from parallel processes
"$root/tests/run_tests.sh" -j 1 "$work/inst/bin/mafft" | tail -1

for f in *.c; do
	[ -f "${f%.c}.gcda" ] || continue
	gcov -f -n "$f" 2>/dev/null | awk -v f="$f" '
		/^Function/ { fn = $2; gsub("\047", "", fn) }
		/^Lines executed/ && fn != "" { split($2, a, ":"); sub("%", "", a[2]);
			print f "\t" fn "\t" a[2] "\t" $4; fn = "" }'
done >"$work/functions.tsv"

awk -F'\t' '{t++; l += $4} $3 > 0 {u++; ul += $4}
	END {printf "%d of %d functions executed (%d of %d lines in executed functions)\n", u, t, ul, l}' \
	"$work/functions.tsv"
echo "details: $work/functions.tsv"
