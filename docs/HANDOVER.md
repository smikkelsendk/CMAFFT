# Handover note (2026-11-30, after M2)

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
- **M2 done**: FFT-NS-i / NW-NS-i (`--maxiterate N`, capped at 16).
  New modules `refine` (dndpre + dvtditr + TreeDependentIteration +
  treeOperation) and `spscore`; see "M2 result" in PLAN.md.
- Not yet supported (cli.c refuses with "not supported (yet)"):
  `--localpair/--globalpair/--genafpair`, `--auto`,
  `--add*`, `--adjustdirection*`, `--anysymbol/--preservecase`, `--parttree`,
  `--aamatrix`, `--treeout`, `--merge`, `--seed`, `--text`. `--thread` is
  accepted but runs single-threaded (threading is M6).
- `make test-all` therefore fails on the M3+ cases; `make test` runs the
  35 supported cases (`tests/supported_cases` is the name regex; add a
  milestone's cases there when it is done).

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

- `make check` = `make test` (35 cases vs `tests/expected/`) + `make unit`
  (differential tests in `tests/unit/`, linked against upstream objects) +
  100 random `m1` and 100 random `m2` cases from `tools/fuzz_compare.py`.
- Bigger fuzz: `python3 -I tools/fuzz_compare.py -n 2000 -s <seed> --options m2`.
  Option pools are `OPTION_SETS[...]`; `FORCED[set]` adds one option group
  to every case (m2: a `--maxiterate` value).  Add a set per milestone.
  Cases where the oracle exceeds 600 s are skipped (reported as SKIP);
  75 x 1200 aa with 16 iterations can take ~9 min.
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

## Next: M3, L-INS-i / G-INS-i / E-INS-i (and -1 variants)

Cases: the `linsi*`, `ginsi*`, `einsi*`, `lins1*`, `gins1*` entries in
`tests/cases.txt` (16).  Upstream pipeline (trace `linsi_p_small`):
`tbfast` (which in this version also runs the pairwise local/global/genaf
alignments itself, writing localhom tables) and then `dvtditr` with
constraints (`-l $weighti`, `constraint = 2`, `bunkatsu = 0`).

Notes from M2 that apply:
- `refine.c` ported only the unconstrained dvtditr path (score_check 1, no
  localhom, `alg 'A'`, `kobetsubunkatsu`).  The constrained path uses
  `part_imp_match_init_strict` / `partA__align` (`partSalignmm.c`) and
  `imp_match_out_sc`; extend `tree_dependent_iteration` with those rather
  than writing a second loop.  With `-l` the anchors are not searched
  (`!bunkatsu` -> one segment).
- dvtditr's own option parser is `dvtditr_args_to_opts` in cli.c; check
  which options tbfast/dvtditr get in the script (`$localparam`, `$algoptit`).
- Start again with stage traces + coverage restricted to the M3 cases.

After M3: M4 (`--auto`, `--add*`, `--adjustdirection*`, `--anysymbol`), M5
(parttree), M6 (threads on per-thread `dp_workspace`, then performance).
