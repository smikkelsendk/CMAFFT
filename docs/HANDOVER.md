# Handover note (2026-11-30, after M1)

Read this first, then `docs/PLAN.md` (scope, milestones, M1 result) and
`README.md` (setup, commands).

## Goal

`cmafft`: a single C binary that reproduces upstream MAFFT 7.526
(`gitlab.com/sysimm/mafft`, commit `0a2319b`) **byte for byte**, without the
`mafft` shell script, helper programs, temp files or global state. RNA
structure aligners, MPI, homologs/sparsecore, ASH/dash/BLAST/FASTA/LAST
modes are out of scope. The user is fine with C (no C++).

## State

- **M0 done**: oracle and tooling (see "Verification" below).
- **M1 done** (commit `1162642`): FFT-NS-1/2 and NW-NS. `src/` holds only
  new global-free modules (11 files, ~6.8k lines, `-Wall -Wextra` clean):
  `cli seqio scoring matrices kmer tree halfmtx progressive dpalign fftalign
  msalign` (listed in Makefile `MODULES`). The table in PLAN.md maps each
  module to the upstream code it replaces.
- Not yet supported (cli.c refuses with "not supported (yet)"):
  `--maxiterate > 0`, `--localpair/--globalpair/--genafpair`, `--auto`,
  `--add*`, `--adjustdirection*`, `--anysymbol/--preservecase`, `--parttree`,
  `--aamatrix`, `--treeout`, `--merge`, `--seed`, `--text`. `--thread` is
  accepted but runs single-threaded (threading is M6).
- `make test-all` therefore fails on the non-M1 cases; `make test` runs the
  29 M1 cases (`tests/m1_cases` is the name regex).

## Local environment (not in git)

- `mafft-upstream/`: pristine upstream checkout (reference source; the unit
  tests compile it into `build/upstream/*.o`).
- `ref/`: upstream installed with `make -C mafft-upstream/core PREFIX=$PWD/ref install`;
  `ref/bin/mafft` is the oracle.
- `build/trace/<case>/NN_<stage>/`: per-stage upstream traces (argv, stdin,
  stdout, temp files before/after), from `tools/trace_stages.sh`.
- `build/coverage/`: gcov build of upstream (`tools/coverage.sh`);
  `python3 -I tools/gcov_view.py FILE.c.gcov [function...]` shows only the
  lines that ran.
- The shell locale is Danish: `printf` with decimals breaks unless
  `LC_ALL=C` (the scripts set it). gcc 16, Linux x86-64, 32 cores.

## Verification (run before every commit)

- `make check` = `make test` (29 cases vs `tests/expected/`) + `make unit`
  (differential tests in `tests/unit/`, linked against upstream objects) +
  200 random cases from `tools/fuzz_compare.py`.
- Bigger fuzz: `python3 -I tools/fuzz_compare.py -n 2000 -s <seed>`.
  Its option pool is `OPTION_SETS["m1"]`; add a new set per milestone.
- Long-sequence (memsave, > 30 kb) path: generate ~4 x 33 kb DNA and compare
  with `ref/bin/mafft`, with and without `--nofft` (not automated yet).

## Method that worked (keep using it)

1. Find what actually runs: `tools/trace_stages.sh` (which stages, exact
   argv) and `tools/coverage.sh` + `gcov_view.py` (which lines).
2. Port a piece directly into a new module with explicit parameters
   (`scoring`, `dp_workspace`, an args struct). Keep floating point order
   and upstream quirks exactly; comment quirks with "sic"/"as upstream".
3. Write a differential test in `tests/unit/` (see `upstream_setup.h`:
   `setup_both()` configures upstream globals + the new `scoring`). Drive
   whole simulated runs, not single calls; compare every output.
4. Mutation-check the test (break the port on purpose, confirm it fails).
5. Switch `cmafft` to the port, run `make check` and a 2000-case fuzz,
   commit. Commit messages end with
   `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

The transplant phase used for M1 (copying upstream into `src/`, unifdef,
`tools/prune_unreachable.sh`) is optional now that the kernels exist.

## Pitfalls already hit

- Upstream kernels keep state in statics. What matters is cross-call state
  that changes results (A__align profile reuse via `previous*`, which depends
  on the buffer growth rule; the `cpmxhist` profile cache). Buffers alone
  don't matter.
- Upstream option parsers advance the pointers inside `argv`; pass copies.
- Reading upstream through a filter that drops `fprintf`/`reporterr` can
  hide that a brace-less `if` only guarded a print. Check the raw source.
- `prune_unreachable.sh` must never touch files in `MODULES`.
- Unit-test link lines must list every module object they depend on
  (`dpalign.o` needs `fftalign.o`; `msalign.o` uses `dpalign.o`).
- `mltaln.h` defines a `rnd()` macro; upstream objects are built with
  `-Denablemultithread`, so tests must be too (TLS globals).

## Next: M2, iterative refinement (FFT-NS-i, NW-NS-i)

Cases: `fftnsi_p_small fftnsi_p_med fftnsi2_p_med fftnsi_d_med
fftnsi_rhodopsin nwnsi_p_small` (+ `auto_p_large` later, M4).

Upstream pipeline (from `build/trace/fftnsi_p_small`):

```
disttbfast -q 0 -E 2 ... (as M1)                          -> pre
dndpre  -y hat2 -b 62 -M 2 -C 0              < pre         -> hat2 (distance matrix from the alignment)
dvtditr -W 0.00001 -E 0.0 -s 0.0 -C 0 -t 0 -F -z 50 -b 62 -f -1.53 -Q 100.0 -h 0
        -I 16 -X 0.1 -p BAATARI2 -K 0        < pre (+hat2) -> pre (refined), infile.tree
```

Notes:
- cli.c caps `--maxiterate` at 16 (`iteratelimit` for BAATARI2) and the
  strategy name becomes `FFT-NS-i` / `NW-NS-i`; script logic for this is in
  `mafft-upstream/core/mafft.tmpl` around lines 1510-1520 and 2690-2700.
- Upstream code: `dndpre.c`, `dvtditr.c`, `tditeration.c`, plus kernels it
  calls with different arguments (Falign with `kobetsubunkatsu`/`fftkeika`,
  A__align/`*_variousdist` variants with `scoringmatrices`). `dp_fft_args`
  already has `kobetsubunkatsu` and `fftkeika` fields, but they are not
  covered by tests yet.
- Start with `tools/coverage.sh`-style coverage restricted to the M2 cases
  (see how M1 did it: reset `.gcda`, run `tests/run_tests.sh -j 1 -k <regex>`
  with the instrumented `mafft`, then `gcov_view.py`).

After M2: M3 (L/G/E-INS-i: `tbfast`, which in this version also runs the
pairwise local/global alignment itself; see trace `linsi_p_small`), M4
(`--auto`, `--add*`, `--adjustdirection*`, `--anysymbol`), M5 (parttree),
M6 (threads on per-thread `dp_workspace`, then performance).
