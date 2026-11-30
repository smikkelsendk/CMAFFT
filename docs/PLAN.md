# cmafft — porting plan

Goal: a single C binary, `cmafft`, that produces **byte-identical** output to
upstream MAFFT for the supported strategies, with no shell script, no helper
programs, no temp files and no global mutable state.

Upstream reference: `mafft-upstream/` (GitLab `sysimm/mafft`, commit
`0a2319b`, 2025-12-11), installed locally in `ref/`.  Both are git-ignored.

## Scope

In: FFT-NS-1/2, FFT-NS-i, NW-NS(-i), L-INS-i/1, G-INS-i/1, E-INS-i,
`--auto`, `--add`/`--addfragments`/`--addlong`/`--addfull`/`--keeplength`,
`--adjustdirection(accurately)`, `--parttree`/`--dpparttree`, scoring options
(`--bl`, `--jtt`, `--tm`, `--kimura`, `--op`/`--ep`, `--aamatrix`),
output formats (fasta, `--clustalout`, `--phylipout`, `--reorder`,
`--treeout`), threads.

Out: RNA structural aligners (`extensions/`, `--mccaskill`, `--contrafold`,
Q/X-INS-i), `mafft-homologs`, `mafft-sparsecore`, MPI, ASH / dash / BLAST /
FASTA / LAST based pair modes.

## Verification tools

| tool | what it does |
|---|---|
| `tests/run_tests.sh` | runs the 66 cases in `tests/cases.txt`; compares stdout + exit code with `tests/expected/` (made by upstream) and reports timings |
| `tools/trace_stages.sh` | reruns upstream with logging wrappers in place of its helper programs; stores argv/stdin/stdout/temp files per stage → per-stage oracle |
| `tools/coverage.sh` | gcov build of upstream run on the corpus → list of functions that are actually executed |
| `tools/gen_testdata.py` | deterministic simulated protein/DNA corpus |

Upstream was confirmed deterministic on the whole corpus (two runs identical).

## What actually runs (coverage, 2026-11-30)

309 of 786 functions run; ~10.6k executable lines, in ~18k lines of
executed functions. Upstream has ~94k raw lines. Untouched files: `Lalignmm.c`,
`MSalign*.c`, `SAalignmm.c`, `nj.c`, `rna.c`, `suboptalign11.c`.

The pipelines used by the corpus (from `trace_stages.sh`):

| pipeline | cases |
|---|---|
| `disttbfast → f2cl` | FFT-NS-1/2, NW-NS, scoring/format/edge cases (30) |
| `disttbfast → dndpre → dvtditr` | FFT-NS-i, NW-NS-i |
| `tbfast` | L-INS-1, G-INS-1 |
| `tbfast → dvtditr` | L/G/E-INS-i |
| `countlen → …` | `--auto` picks one of the above |
| `countlen → disttbfast` | `--add`, `--add --keeplength` |
| `countlen → dndpre → pairlocalalign → addsingle` | `--addfragments`, `--addlong`, `--addfull` |
| `makedirectionlist → setdirection → disttbfast` | `--adjustdirection*` |
| `splittbfast` | `--parttree`, `--dpparttree` |
| `replaceu/restoreu` | `--preservecase`, `--anysymbol` |

## Target architecture

```
src/
  cli.c          option parsing + strategy selection (replaces mafft.tmpl)
  seqio.c        FASTA reading, name handling, output formats (replaces f2cl, io.c parts)
  alphabet.c     residue encoding, U/T + case handling (replaces replaceu/restoreu)
  scoring.c      matrices (BLOSUM/JTT/TM/DNA/user), gap penalties → aln_params
  distance.c     k-mer (6mer) distances, pairwise-DP distances
  tree.c         guide tree (UPGMA variants), sequence weights, tree I/O
  pairwise.c     global / local / genaf pairwise DP (Galign11, Lalign11, genalign11)
  profile.c      profile–profile DP (Salignmm, partSalignmm, Dalignmm)
  fftanchor.c    FFT anchoring (Falign, fft.c, fftFunctions.c)
  progressive.c  tree-driven merge loop (shared by disttbfast/tbfast)
  refine.c       iterative refinement (dvtditr, tditeration)
  add.c          --add family (addsingle, addfunctions)
  direction.c    --adjustdirection (makedirectionlist, setdirection)
  parttree.c     --parttree / --dpparttree (splittbfast)
  cmafft.h       public API
```

Rules:

1. **No mutable globals.** Settings live in a read-only `aln_params` built once
   by `cli.c`; data in an `msa` struct; scratch memory in a per-thread
   `workspace` passed explicitly. This replaces upstream's ~270 globals and
   ~780 function-local static buffers (and their TLS variants).
2. **No temp files.** Stages pass data structures in memory.
3. **The library does no I/O to stdout/stderr** except through a logging
   callback; `cli.c` owns I/O.
4. **Byte-identical first, faster second.** A module must match the oracle
   before it is optimised. Keep float/double choices and loop order where they
   affect results; record any intentional deviation in this file.

## Milestones

| # | milestone | cases that must pass |
|---|---|---|
| M0 | foundation: oracle, corpus, coverage, stage traces | ✅ done |
| M1 | `seqio` + `scoring` + `kmer` + `tree` + `dpalign` + `fftalign` + `msalign` + `progressive` → FFT-NS-1/2, NW-NS | ✅ 29 cases; no upstream code left in `src/` |
| M2 | `refine` → FFT-NS-i, NW-NS-i | ✅ +6 (35 cases) |
| M3 | `pairwise` + `tbfast` path → L/G/E-INS-1/i | +16 |
| M4 | `--auto`, `--add*`, `--adjustdirection*`, `--preservecase`/`--anysymbol` | +12 |
| M5 | `parttree` | +2 |
| M6 | threads, then performance work (memory layout, SIMD in DP inner loops, fewer copies) | all, faster |

Inside each milestone, modules are checked first against the per-stage traces
(e.g. the distance matrix / guide tree `disttbfast` writes to `trace` and
`order`) and then end to end.

## How each milestone is ported

Rewriting MAFFT's kernels from scratch would be risky: results depend on
cross-call state (for example `A__align` reuses profiles based on static
"previous call" variables) and on exact floating point order. Each
milestone therefore goes through three phases, with the regression tests
green after every step:

1. **Transplant.** Copy the upstream files a pipeline needs into `src/`,
   turn the stage `main()`s into functions that read and write in-memory
   streams, and drive them from `cli.c`. Output is identical by construction.
2. **Prune.** (a) `unifdef` resolves constant conditionals and drops the
   pthread code; each file is checked to preprocess to the same tokens.
   Functions the linker reports as unreachable (`--gc-sections`) are deleted.
   (b) Branches for options cmafft will never support are removed by hand.
3. **Restructure.** Split into the modules above, replace globals with
   `aln_params` / `workspace` structs, replace in-memory FASTA hand-offs with
   data structures, then optimise.

### M1 result

All of FFT-NS-1/2 and NW-NS runs on new, global-free modules (6.8k lines,
built with `-Wall -Wextra`):

| module | replaces (upstream) |
|---|---|
| `cli.c` | `mafft.tmpl` (option handling, strategy selection) |
| `seqio.c` | `f2cl`, input parsing in `io.c` |
| `scoring.c`, `matrices.c` | `constants()`, `blosum.c`, `JTT.c` |
| `kmer.c` | 6-mer distances in `disttbfast.c` |
| `tree.c` | guide tree, leaf order, weights (`mltaln9.c`) |
| `progressive.c` | `disttbfast()` / `treebase()` |
| `dpalign.c` | `G__align11`, `A__align` (incl. profile cache and reuse) |
| `fftalign.c` | `Falign`, `Falign_udpari_long`, `fft`, `fftFunctions.c` |
| `msalign.c` | `MSalignmm` (linear memory, > 30 kb) |

All scratch memory lives in a `dp_workspace`; scoring is an immutable
`scoring` struct. The order of floating point operations, and upstream
quirks that affect results, are kept on purpose and documented at the
places they occur.

Verification: 29/29 regression cases; differential tests against
upstream's own code (`make unit`); 2000/2000 random comparisons; 33 kb
inputs for the memsave path. Larger benchmarks (1000 proteins x 300 aa,
200 x 3 kb DNA): identical output, 7-17% faster than upstream, similar
memory.

### M2 result

FFT-NS-i and NW-NS-i (`--maxiterate N`) run in-process:

| module | replaces (upstream) |
|---|---|
| `refine.c` | `dndpre` main (distances from the alignment, incl. the 3-decimal rounding of the `hat2` file), `dvtditr` main (tree, conserved-block anchors via `searchAnchors`, segments), `TreeDependentIteration`, `treeOperation.c` (unrooted tree, branch weights, per-branch sequence weights) |
| `spscore.c` | `naivepairscore11`/`naivepairscorefast`, `intergroup_score` (shared with `progressive.c`) |
| `fftalign.c` | gained `memsave` (upstream `alg 'M'` inside `Falign`, used by dvtditr when the alignment is > 50 000 columns) |

`cli.c` builds the `dndpre`/`dvtditr` argument vectors as the script does and
parses them with stage-specific parsers (dndpre gets no gap penalties;
dvtditr gets `-f`/`-Q`/`-h` but not `-g`, and `-Q` < 100 becomes 2.0).

Verification: 35/35 regression cases; 1000 random `m2` cases (M1 options
plus a forced `--maxiterate`) identical (one needed ~9 min per program and
was compared without the timeout); 1/2 sequences, conserved inputs that
split into segments, and 51 kb DNA (memsave in both stages) checked by hand.
Coverage of `refine.c` over random inputs: everything except the distance
clamps (negative / > 9) and error exits.

Mutation checks: the regression cases catch missing hat2 rounding, missing
MINLEN and the iteration direction; the fuzz additionally catches perturbed
branch weights.  Not caught by either: the `minimumweight` floor (weights
< 1e-5 need large trees) and the doubled gap-row term in `intergroup_score`,
which adds nothing because the gap row of the score matrix is zero for all
built-in models (kept anyway, as upstream).  No separate differential unit test was written for M2; the
end-to-end oracle covers the same ground.

### Lessons for M2+

- Differential tests that link upstream's objects and simulate whole runs
  found no porting errors in the kernels, but mutation checks showed which
  paths they actually exercise; keep doing both.
- Reading code through a "drop the debug prints" filter can hide that an
  `if` without braces guarded a print; check such spots in the raw source.
- `tools/prune_unreachable.sh` must only touch legacy files.
