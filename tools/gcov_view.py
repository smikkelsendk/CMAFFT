#!/usr/bin/env python3
"""Condensed view of a .gcov file: executed code only.

  python3 -I tools/gcov_view.py FILE.c.gcov [FUNCTION ...]

Unexecuted lines (#####), and non-code lines sandwiched between them, are
collapsed into one "... N lines not run" marker.  Blank lines and comment-only
lines are dropped.  With FUNCTION names, only those functions are printed
(a function starts at a line matching "^name(" or "^type name(").
"""
import re
import sys


def parse(path):
    rows = []
    for raw in open(path, errors="replace"):
        parts = raw.rstrip("\n").split(":", 2)
        if len(parts) < 3:
            continue
        cnt, ln, code = parts[0].strip(), parts[1].strip(), parts[2]
        if not ln.isdigit() or int(ln) == 0:
            continue
        rows.append((cnt, int(ln), code))
    return rows


def main():
    path, funcs = sys.argv[1], sys.argv[2:]
    rows = parse(path)
    if funcs:
        pat = re.compile(r"^(?:[A-Za-z_][\w \*]*[\s\*])?(%s)\s*\(" % "|".join(map(re.escape, funcs)))
        keep = []
        inside = False
        depth = 0
        seen_open = False
        for r in rows:
            code = r[2]
            if not inside and pat.match(code) and not code.rstrip().endswith(";"):
                inside, depth, seen_open = True, 0, False
                keep.append(None)  # separator
            if inside:
                keep.append(r)
                depth += code.count("{") - code.count("}")
                if "{" in code:
                    seen_open = True
                if seen_open and depth <= 0:
                    inside = False
        rows = keep

    out = []
    skipped = 0
    pending = []  # '-' lines that might be inside an unexecuted run
    for r in rows:
        if r is None:
            out.append("")
            continue
        cnt, ln, code = r
        s = code.strip()
        if cnt in ("#####", "=====", "%%%%%"):
            skipped += 1 + len(pending)
            pending = []
            continue
        if cnt == "-":
            if not s or s.startswith(("//", "/*", "*")) and not s.startswith("*/") and "*/" not in s[2:] or s.startswith("#if 0"):
                continue
            pending.append((cnt, ln, code))
            continue
        # executed line
        if skipped:
            out.append(f"      ... {skipped} lines not run")
            skipped = 0
        for p in pending:
            out.append(f"{p[1]:5d}        {p[2]}")
        pending = []
        out.append(f"{ln:5d} {cnt:>6} {code}")
    if skipped:
        out.append(f"      ... {skipped} lines not run")
    for p in pending:
        out.append(f"{p[1]:5d}        {p[2]}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
