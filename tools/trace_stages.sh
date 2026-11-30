#!/usr/bin/env bash
# Record every helper-program invocation the upstream `mafft` script makes.
#
#   tools/trace_stages.sh [-k REGEX] [OUTDIR]
#
# For each case in tests/cases.txt (optionally filtered by REGEX), the
# upstream script is run with MAFFT_BINARIES pointing at a directory of
# logging wrappers.  Each helper call is saved as
#
#   OUTDIR/<case>/NN_<program>/argv      one argument per line
#   OUTDIR/<case>/NN_<program>/stdin     data read from stdin
#   OUTDIR/<case>/NN_<program>/stdout    data written to stdout
#   OUTDIR/<case>/NN_<program>/rc        exit code
#   OUTDIR/<case>/NN_<program>/before/   temp-dir files before the call
#   OUTDIR/<case>/NN_<program>/after/    temp-dir files changed/created by it
#
# This gives a per-stage oracle: a ported stage can be fed `before/` +
# `stdin` + `argv` and must reproduce `stdout` and `after/`.
set -u
export LC_ALL=C
root=$(cd "$(dirname "$0")/.." && pwd)
filter=.
while getopts "k:" o; do
	case $o in k) filter=$OPTARG ;; *) exit 2 ;; esac
done
shift $((OPTIND - 1))
out=${1:-$root/build/trace}
real=$root/ref/libexec/mafft
[ -d "$real" ] || { echo "reference install missing: $real" >&2; exit 1; }

wrapdir=$(mktemp -d)
trap 'rm -rf "$wrapdir"' EXIT
for p in "$real"/*; do
	name=$(basename "$p")
	cat >"$wrapdir/$name" <<EOF
#!/usr/bin/env bash
real="$real/$name"
n=\$(( \$(cat "\$TRACE_DIR/.count" 2>/dev/null || echo 0) + 1 ))
echo \$n >"\$TRACE_DIR/.count"
d="\$TRACE_DIR/\$(printf %02d \$n)_$name"
mkdir -p "\$d/before" "\$d/after"
printf '%s\n' "\$@" >"\$d/argv"
for f in *; do [ -f "\$f" ] && cp "\$f" "\$d/before/"; done
if [ -t 0 ]; then : >"\$d/stdin"; else cat >"\$d/stdin"; fi
"\$real" "\$@" <"\$d/stdin" | tee "\$d/stdout"
rc=\${PIPESTATUS[0]}
echo \$rc >"\$d/rc"
for f in *; do
	[ -f "\$f" ] || continue
	cmp -s "\$f" "\$d/before/\$f" 2>/dev/null || cp "\$f" "\$d/after/"
done
exit \$rc
EOF
	chmod +x "$wrapdir/$name"
done

grep -vE '^\s*(#|$)' "$root/tests/cases.txt" |
	sed -E 's/^\s*([^ |]+)\s*\|\s*(.*)$/\1\t\2/' |
	awk -F'\t' -v f="$filter" '$1 ~ f' |
	while IFS=$'\t' read -r name args; do
		export TRACE_DIR=$out/$name
		rm -rf "$TRACE_DIR"
		mkdir -p "$TRACE_DIR"
		D=$root/tests/data
		eval "MAFFT_BINARIES=\$wrapdir \"$root/ref/bin/mafft\" $args" >"$TRACE_DIR/final.out" 2>/dev/null </dev/null
		rm -f "$TRACE_DIR/.count"
		if cmp -s "$TRACE_DIR/final.out" "$root/tests/expected/$name.out"; then s=ok; else s=MISMATCH; fi
		echo "$s $name: $(ls "$TRACE_DIR" | grep -v final.out | sed 's/^[0-9]*_//' | tr '\n' ' ')"
	done
