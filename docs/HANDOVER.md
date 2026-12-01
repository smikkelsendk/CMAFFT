# Handover note (2026-12-01, after M6 threads)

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
- **M3 done**: L/G/E-INS-1/i (`--localpair/--globalpair/--genafpair`).
  New modules `pairwise` (pairlocalalign), `localhom` (constraint
  tables), `tbfast`; constrained paths added to `dpalign`, `fftalign`,
  `refine`; see "M3 result" in PLAN.md.
- **M4 done**: `--auto`, `--anysymbol/--preservecase`,
  `--adjustdirection(accurately)`, `--add` (+ `--keeplength`,
  `--maxiterate`), `--addfragments/--addfull/--addlong` (+ `--keeplength`).
  New modules `alphabet` (replaceu/restoreu), `direction`
  (makedirectionlist/setdirection), `add` (addfunctions.c), `addsingle`;
  `nadd` paths added to `progressive`, `refine`, `pairwise`; see "M4
  result" in PLAN.md.
- **M5 done**: `--parttree`, `--dpparttree` (+ `--partsize`, `--groupsize`).
  New module `parttree` (splittbfast); `restoreu` now maps records by their
  `_os_<i>_oe_` number; see "M5 result" in PLAN.md.
- **M6 (threads) done**: `--thread N` / `--thread -1` use N threads in the
  6-mer and MSA distances, the all-pairs stage, the progressive trees
  (FFT-NS, NW-NS, x-INS) and the iterative refinement (speculative trials,
  committed in upstream's order).  Output is identical for every N (=
  upstream `--thread 0`); upstream's own threaded refinement is not
  deterministic, so that is the only reproducible target.  New module
  `parallel` (`par_for`, `par_tree`, `par_run`, `par_sync`).  First
  exact kernel speedups: integer SP scores, dense `match_calc`.  See "M6
  result" in PLAN.md (benchmarks, why each part is exact).
- Not yet supported (cli.c refuses with "not supported (yet)" or "unknown
  option"): `--fastaparttree`, `--memsave`, `--aamatrix`, `--treeout`, `--merge`, `--seed`, `--text`, `--weighti`,
  `--unalignlevel/--allowshift`, `--retree 0` with the pair options, `--add`
  with L/G/E-INS, `--addfragments` with `--localpair`/`--6merpair`,
  `--addtotop/--addtoroot/--addprofile/--mapout`, `--auto` on >= 20000
  sequences.  Still single-threaded: `addsingle` (`--addfragments` etc.
  after the pairwise stage), `parttree`, `direction`, the `--add` tree.
- `make test-all` and `make test` both run all 66 corpus cases now
  (`tests/supported_cases` is the name regex).
- `--retree 0` (tree output mode upstream: disttbfast `-T`) gives different
  output from upstream for FFT-NS; it is not refused yet.  Found in M5, not
  fixed.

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

- `make check` = `make test` (64 cases vs `tests/expected/`) + `make unit`
  (differential tests in `tests/unit/`, linked against upstream objects) +
  100 random `m1`, `m2` and `m3` cases and 50 of each M4/M5 set (`m4add`,
  `m4frag`, `m4dir`, `m4any`, `m4auto`, `m5`) from `tools/fuzz_compare.py`,
  and 50 each of m1/m2/m3/m4add/m5 with `--thread 4` (for cmafft only:
  `fuzz_compare.py --thread N` compares threaded cmafft with the
  single-threaded oracle).
- Bigger fuzz: `python3 -I tools/fuzz_compare.py -n 2000 -s <seed> --options m2`.
  Option pools are `OPTION_SETS[...]`; `FORCED[set]` adds one option group
  to every case (m2: a `--maxiterate` value; m3: a pair option and an
  iteration count).  Add a set per milestone.  `CMAFFT=<binary>` and
  `FUZZ_OUT=<dir>` let a second run (e.g. a mutant) go in parallel.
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

## Pitfalls from M3

- Before porting a "stale buffer" quirk, check whether the stale values
  can reach a comparison: upstream's `impmtx` row `lgth1` is read but only
  feeds the last DP row, so it is harmless (see PLAN.md, M3 result).
  Where state does matter (profile reuse, M1), give each upstream static
  its own instance with the same growth rule.
- Data that passes between stages through text files must go through the
  same formatting (hat2 `%#6.3f` read 6 chars at a time, hat3 `%7.5f`).
- tbfast's argv has two parsers (`_ ... _` is pairlocalalign's); the same
  letter means different things in each (`-L`, `-O`, `-l`, `-u`).

## Pitfalls from M4

- Upstream globals that look local: `newgapstr` (the `=` gap of `--add`
  merges) reaches every aligner called inside a merge, including the 1x1
  aligner inside Falign; `legacygapcost` reaches `profilealignment`.  When
  porting a function that calls an aligner, check which globals it reads.
- `gcov` prints localized text ("Linjer kørt"); run it with `LC_ALL=C`.
- `unifdef -k -x 2 -DSMALLMEMORY=1 ...` gives a readable copy of an
  upstream file (`#if 0` blocks hide duplicate `case` labels).
- Two fuzz runs used to share `build/fuzz/caseN.fa` and delete each other's
  files; case files are now named after the option set and seed.

## Uncommitted work

None (M3-M5 committed as d8c834f, M6 threads as the commit after it).

## Pitfalls from M5

- A stage that never seeds `rand()` still depends on it: splittbfast draws
  from glibc's initial state.  Port the generator (see `parttree.c`), do
  not call libc `rand()` (another module could consume numbers).
- The script skips f2cl for FASTA with `--linelength -1` (it copies
  `pre`), so anything f2cl would normalise (here: 255-character titles)
  survives only in that case.
- A stage's output order can differ from the input order (splittbfast
  without `-x`); `restoreu` matches by the `_os_<i>_oe_` number, not by
  position.
- A coverage build (`-O0 --coverage`) of cmafft gives the same output as
  `-O3` (checked on 200 m5 cases), so it can be used with the fuzz.

## Pitfalls from M6

- The machine is a hybrid i9-13900K (8 P-cores with HT + 16 E-cores);
  `perf report` prints one section per PMU (`cpu_atom` first, then
  `cpu_core`); read the second.  Timings with more than ~16 threads are
  noisy, and a background fuzz run skews every benchmark.
- An FP-order change in a kernel rarely shows in the output (summing
  `match_calc` backwards: 1/100 fuzz cases).  Prove exactness (integer
  sums, +-0 terms) rather than relying on the fuzz; `diff_profile` is the
  closest check.
- `perf record -g` failed silently here; plain `perf record` works.

## Next

**First: real-data harness (decided with the user, 2026-12-01).**  Before
more performance work, add a harness that runs real alignment benchmarks
through upstream and cmafft, so later optimisations are checked and
profiled on real data, not only on simulated inputs:

1. Ask the user whether to download the datasets or use their copies:
   BAliBASE 3 (lbgi.fr; ~218 reference sets + full-length variants) and a
   few HomFam families (large families, 10^3-10^5 sequences).  Put them in
   a git-ignored `bench/` (like `ref/`), never in git.
2. `tools/realbench.sh` (or .py): for each input x mode (`--auto`,
   FFT-NS-2, FFT-NS-i, L-INS-i, G-INS-i, E-INS-i, `--parttree`), run
   upstream `--thread 0`, cmafft `--thread 0` and `--thread 16`; compare
   bytes; record wall time and peak memory (`/usr/bin/time -f "%e %M"`);
   print a table like "M6 result".  Skip L/G/E-INS on large sets
   (> ~200 sequences) and cap upstream runtime per case.
3. `make realcheck`: BAliBASE x all modes, identity only (too slow for
   `make check`).  Rerun it after every kernel optimisation: an FP-order
   change shows in only ~1/100 fuzz cases (M6 mutation check).
4. Take a speed baseline on a few real families now and profile them; the
   hot spots may differ from the simulated `gen_testdata` inputs
   (anchors, gap patterns, refinement accept rate).

Accuracy (SP/TC with `bali_score`) needs no run: output is byte-identical
to MAFFT 7.526, so the scores are MAFFT's.  The final published speed
table (and big HomFam FFT-NS-i runs, hours single-threaded) comes at the
end of development.

Then performance, single-threaded: A__align's DP loop (`dp_align_profile`,
~45% of FFT-NS-i) and `match_calc` (~40%) dominate refinement; the DP
loop is latency-bound on the horizontal chain (a two-pass split was
slower).  Refinement speedup from threads is limited by accepts: every
accepted trial drains the running (stale) trials, which cannot stop inside
Falign; a cancel flag checked inside the DP loops would help.  Threads not
yet used: `addsingle`, `parttree`, `direction`, the `--add` tree.
Open follow-ups, if wanted: `--retree 0` (see State), `--treeout`;
M4 follow-ups: `--add` with L/G/E-INS (tbfast `nadd`),
`--addfragments` with `--localpair`/`--6merpair` (addsingle without `-d`),
`--mapout`.  Unverified: upstream's switch to the memsave aligner
(`alg = 'M'`) is global and stays on for the second guide tree of
FFT-NS-2, while `progressive.c` resets it per tree; a 3 x 31 kb + 5 x 600
test gave identical output, so it may not be observable.
