#!/usr/bin/env python3
"""Randomised comparison of cmafft against upstream MAFFT.

  python3 -I tools/fuzz_compare.py [-n CASES] [-s SEED] [-j JOBS] [--options SET]

Generates random inputs (protein or nucleotide, varying size, divergence,
length, input gaps, short sequences) and random option combinations from
the chosen SET, runs both programs and reports any difference in stdout or
exit status.  Failing inputs are kept in build/fuzz/ for reproduction.
"""
import argparse
import concurrent.futures
import os
import random
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = os.path.join(ROOT, "ref", "bin", "mafft")
NEW = os.path.join(ROOT, "build", "cmafft")
OUT = os.path.join(ROOT, "build", "fuzz")
TIMEOUT = 600

AA = "ARNDCQEGHILKMFPSTWYV"
NT = "ACGT"

OPTION_SETS = {
    # options cmafft supports in milestone 1
    "m1": [
        [], ["--retree", "1"], ["--retree", "2"], ["--retree", "3"], ["--nofft"],
        ["--fft"], ["--6merpair"],
        ["--bl", "30"], ["--bl", "45"], ["--bl", "80"], ["--bl", "100"],
        ["--jtt", "100"], ["--tm", "250"], ["--kimura", "1"], ["--kappa", "4"],
        ["--op", "2.5"], ["--op", "0.5"], ["--ep", "0.3"], ["--exp", "0.1"],
        ["--fmodel"], ["--nwildcard"], ["--averagelinkage"], ["--minimumlinkage"],
        ["--mixedlinkage", "0.5"], ["--unweight"], ["--leavegappyregion"],
        ["--amino"], ["--nuc"], ["--reorder"], ["--clustalout"], ["--phylipout"],
        ["--linelength", "-1"], ["--linelength", "80"],
    ],
}
# milestone 2: iterative refinement, combined with the M1 options
OPTION_SETS["m2"] = OPTION_SETS["m1"]
# one of these is added to every case of the set
FORCED = {
    "m2": [["--maxiterate", "1000"], ["--maxiterate", "1000"], ["--maxiterate", "2"],
           ["--maxiterate", "1"], ["--maxiterate", "5"], ["--maxiterate", "20"]],
}


def evolve(rng, alpha, nseq, length, sub, indel):
    root = [rng.choice(alpha) for _ in range(length)]
    pool = [root]
    while len(pool) < nseq:
        parent = pool.pop(rng.randrange(len(pool)))
        for _ in range(2):
            child = []
            for c in parent:
                r = rng.random()
                if r < indel / 2:
                    continue
                if r < indel:
                    child.extend(rng.choice(alpha) for _ in range(rng.randint(1, 5)))
                child.append(rng.choice(alpha) if rng.random() < sub else c)
            pool.append(child or [rng.choice(alpha)])
    rng.shuffle(pool)
    return ["".join(s) for s in pool[:nseq]]


def make_input(rng):
    nuc = rng.random() < 0.4
    alpha = NT if nuc else AA
    nseq = rng.choice([2, 3, 4, 5, 8, 13, 20, 40, 75])
    length = rng.choice([5, 12, 40, 100, 300, 800] + ([2500] if nseq < 10 else []))
    seqs = evolve(rng, alpha, nseq, length, rng.uniform(0.02, 0.5), rng.uniform(0.0, 0.06))
    out = []
    for i, s in enumerate(seqs):
        if rng.random() < 0.1:
            s = s.lower()
        if rng.random() < 0.1:  # pre-existing gaps
            s = "".join(c + ("-" if rng.random() < 0.05 else "") for c in s)
        if nuc and rng.random() < 0.05:
            s = s[:3] + "N" + s[4:]
        if not nuc and rng.random() < 0.05:
            s = s[:3] + "X" + s[4:]
        name = f"s{i} random title {rng.randint(0, 999)}"
        width = rng.choice([60, 70, 1000])
        out.append(">" + name + "\n" + "\n".join(s[j:j + width] for j in range(0, len(s), width)) + "\n")
    return "".join(out)


def run(cmd):
    try:
        p = subprocess.run(cmd, capture_output=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return "timeout", b""
    return p.returncode, p.stdout


def one(case):
    idx, seed, optset = case
    rng = random.Random(seed)
    text = make_input(rng)
    opts = []
    for _ in range(rng.choice([0, 1, 1, 2, 3])):
        opts += rng.choice(OPTION_SETS[optset])
    if optset in FORCED:
        opts += rng.choice(FORCED[optset])
    path = os.path.join(OUT, f"case{idx}.fa")
    with open(path, "w") as f:
        f.write(text)
    ref = run([REF] + opts + [path])
    if ref[0] == "timeout":  # the oracle is too slow on this one; skip it
        os.remove(path)
        return idx, True, opts, path, "timeout", None
    new = run([NEW] + opts + [path])
    ok = ref == new
    if ok:
        os.remove(path)
    return idx, ok, opts, path, ref[0], new[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-n", type=int, default=100)
    ap.add_argument("-s", type=int, default=1)
    ap.add_argument("-j", type=int, default=os.cpu_count())
    ap.add_argument("--options", default="m1", choices=sorted(OPTION_SETS))
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    cases = [(i, a.s * 1000003 + i, a.options) for i in range(a.n)]
    fails = skipped = 0
    with concurrent.futures.ThreadPoolExecutor(a.j) as ex:
        for idx, ok, opts, path, rrc, nrc in ex.map(one, cases):
            if rrc == "timeout":
                skipped += 1
                print(f"SKIP case {idx}: oracle timed out ({' '.join(opts)})")
            if not ok:
                fails += 1
                print(f"DIFF case {idx}: {' '.join(opts)} {path} (rc ref {rrc}, new {nrc})")
    print(f"{a.n - fails - skipped}/{a.n - skipped} identical" + (f" ({skipped} skipped)" if skipped else ""))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
