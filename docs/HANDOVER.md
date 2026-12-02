# Handover note (2026-12-02, M11 done: --addprofile; M10 gated)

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
- **M7 harness done**: `tools/realbench.py` (`fetch`, `run`) and `make
  realcheck`: BAliBASE 3 (386 inputs) and HomFam (94 families) in the
  git-ignored `bench/`; all 2702 BAliBASE x mode x thread runs identical.
  Speed baseline in "M7 result" in PLAN.md.  Testing is now two-level
  (`make quick` / `make gate`), see "Testing levels" in PLAN.md.
- **M8 done** (gate passed, see "M8 result" in PLAN.md):
  `--large`/`--memsavetree` and `--auto` on 20000-199999 sequences
  (compact guide tree: `kmer_nearest`, `guide_tree_compact`,
  `msa_nearest`; HomFam 21k-50k families identical); `--retree 0`
  (noalign flag in progressive/tbfast, input output unaligned);
  `--treeout` (`guide_tree_newick`, last tree wins, as `infile.tree`);
  `--aamatrix` (`matrix_user`, a port of loadaamtx with stdio's
  fgets/feof semantics; `X` is not removed before pairwise alignment
  with a user matrix, as upstream's `nblosum > 0` test); `--add` with
  L/G/E-INS (tbfast nadd path, `add_merge_plan` shared with
  progressive.c); `--addfragments/--addfull/--addlong` with `--localpair`
  (addsingle without `-d`: full constraint table, `lh_full_*` in
  localhom.c) and `--6merpair` (`kmer_distance_add`); `--mapout` /
  `--mapoutfile` (`deletemap_text` in cli.c, `<addfile>.map`).
- **M9 done** (performance, see "M9 result" in PLAN.md): exact kernel
  work (`match_calc` on non-zero profile rows + AVX2 clone, branch-free
  DP rows via inline-asm `maxsd`/`comisd`+`cmov`, `lh_fill_imp` residue
  maps, SSE2 `sp_pairscore`), stale refinement trials stop inside the
  DP, threads for addsingle, parttree (`par_dag`) and
  `--adjustdirectionaccurately`, lazy member lists (memory).  BAliBASE
  (>= 80 seqs): 1.4-3.5x upstream on one thread, 3.9-7.3x on 16.
- Not yet supported (cli.c refuses with "not supported (yet)" or "unknown
  option"): `--fastaparttree`, `--memsave`, `--seed`, `--text`,
  `--weighti`, `--10merpair` with
  fragments, `--addtotop/--addtoroot/--compactmapout`,
  `--large` with the pair options or `--parttree` (also when `--auto`
  picks parttree on >= 200000 sequences),
  `--treeout` with `--parttree` or `--addfragments`.  Still
  single-threaded: the `--add` tree (upstream too: its merges change rows
  outside the merged groups), addsingle with `--localpair` or near the
  memsave switch, the steps of `direction` (each sees earlier reversals),
  the fast (non-accurate) `--adjustdirection`.
- `make test-all` and `make test` both run all corpus cases (132 now)
  (`tests/supported_cases` is the name regex).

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
- `bench/`: real data from `tools/realbench.py fetch` (BAliBASE tarball from
  lbgi.fr; HomFam from Zenodo record 3899933 because clustal.org blocks
  scripts behind Cloudflare: its 2011 `*_ref.vie`/`*_test-only.vie`
  files, combined into `bench/homfam/inputs/<fam>.fa`), upstream output
  cache `bench/out/ref/`, result TSVs `bench/results/`.
- The shell locale is Danish: `printf` with decimals breaks unless
  `LC_ALL=C` (the scripts set it). gcc 16, Linux x86-64, 32 cores.

## Verification (two levels; see "Testing levels" in PLAN.md)

- **Inner loop** (each feature / optimisation, minutes): `make quick`,
  narrowed with `QUICKSETS=... QUICKK=...` to the work at hand, plus the
  module's unit test; commit locally after each feature.
- **Gate** (once per set of features, before calling it done):
  `make gate` = `make check` + `make realcheck`, and a 2000-case fuzz of
  each affected option set:
  `python3 -I tools/fuzz_compare.py -n 2000 -s <seed> --options m2`.
- `make check` = `make test` (66 cases vs `tests/expected/`) + `make unit`
  (differential tests in `tests/unit/`, linked against upstream objects) +
  random cases of every option set, single-threaded and with `--thread 4`
  (`fuzz_compare.py --thread N` compares threaded cmafft with the
  single-threaded oracle).
- `make realcheck`: BAliBASE x 7 modes, cmafft `--thread 0` and `4`,
  identity only (~35 min the first time, upstream cached afterwards in
  `bench/out/ref/`).  `realbench.py run` with `-j 1` (default) times
  upstream, cmafft `--thread 0` and `--thread 16` per case (wall, peak
  RSS via GNU time); differing outputs go to `bench/out/diff/`.
- Fuzz details: option pools are `OPTION_SETS[...]`; `FORCED[set]` adds one
  option group to every case (m2: a `--maxiterate` value; m3: a pair option
  and an iteration count).  Add a set per milestone.  Upstream outputs are
  cached in `build/fuzz_cache/` (key: input, add input, options), so fixed
  seeds only rerun cmafft.  `CMAFFT=<binary>` and `FUZZ_OUT=<dir>` let a
  second run (e.g. a mutant) go in parallel.  Cases where the oracle
  exceeds 600 s are skipped (SKIP).
- Speed: `tools/perfbench.sh [-b binary] [-t threads] [-k regex] [-r n]`
  times 8 synthetic cases (generated into `build/perf/`, upstream
  outputs cached there) and checks identity; compare two builds by
  building the old commit into `build/cmafft.<name>` (`git stash`, `make`,
  `cp`).  Real data: `realbench.py run -j 1` (see M9 result for the set).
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

None.  M8 is committed locally (last: 417c299 + this docs commit); not
pushed.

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

## Pitfalls from M8

- The script decides some things before it changes `cycle` (e.g. `-T`
  for `--retree 0` at line 1782, before `cycle=1` for two sequences or
  fragments): capture such decisions in their own flag.
- `--auto` below 20000 sequences resets `treeext` (cancels `--large`).
- With `--aamatrix` (`nblosum = -1`) upstream does not remove `X` before
  the pairwise alignments (`nblosum > 0` test in pairlocalalign); found
  only by the fuzz (inputs with `X`), not by the scoring tables.
- Parsers that read a file with `fgets`/`feof` keep the old buffer at EOF;
  port them with the same semantics (`mf_gets` in matrices.c).
- `pkill -f PATTERN` matches the shell that runs it; don't use it with a
  pattern that is in the same command line.
- Fuzz sets must avoid refused combinations (e.g. `--large` with the pair
  options), or every hit is a false DIFF.
- Memory bugs show up as rare, input-dependent failures (a use-after-free
  in `anysymbol_restore` survived since M4: 6 of 18000 fuzz cases).
  Check with sanitizers through the fuzz: build
  `gcc -std=gnu99 -ffp-contract=off -O1 -g -fsanitize=address,undefined
  -fno-omit-frame-pointer -o cmafft_asan src/*.c -lm -lpthread` and run
  `CMAFFT=wrapper.sh` where the wrapper sets
  `ASAN_OPTIONS=detect_leaks=0:exitcode=99` and
  `UBSAN_OPTIONS=halt_on_error=1:exitcode=98` (a report becomes a DIFF).
  2026-12-01: corpus + ~3600 fuzz cases (all sets, also `--thread 4`)
  clean.  valgrind works the same way (`--error-exitcode=99`).
- Upstream itself has heap overflows (`restorecommongaps`: buffers of
  `alloclen`, one short); give the port enough room, keep the contents.
- Side files (`.tree`, `.map`) are compared by `run_tests.sh` (collected
  into `<case>.tree`) and by `fuzz_compare.py` (appended to stdout).

## Pitfalls from M9

- GCC turns `x > y ? a : b` into a branch when an operand is loaded from
  memory, unpredictably per loop; with random DP conditions that cost
  ~20%.  `sel_gt` / `sel_gt_i` / `sel_ge_i` (dpalign.c) force `maxsd` /
  `comisd`+`cmov` with inline asm; check `perf stat -e
  cpu_core/branch-misses/` after touching a DP loop.  Intrinsics
  (`_mm_max_sd`) cost extra `movq`s; plain masks cost 4-5 instructions.
- The DP loop is throughput-bound (IPC ~4.4), not latency-bound: fewer
  instructions per cell helped, interleaving two rows did not.
- Measure each change against the previous build (`perfbench.sh -b`):
  the machine drifts by ~5% over a day, and "improvements" were twice
  regressions (SIMD `sp_intergroup_score`, the first `sp_pairscore`).
- Upstream state carried across loop iterations (the memsave switch in
  addsingle and parttree, row reallocation) is what blocks parallelism;
  either prove it cannot trigger or abort and redo serially (parttree).
- ThreadSanitizer: build with `-fsanitize=thread -O1 -g` and the same
  `CMAFFT=` wrapper (`TSAN_OPTIONS=exitcode=97:halt_on_error=1`).
- `target_clones` (the AVX2 `match_calc`) makes sanitizer builds crash at
  startup (the ifunc resolver runs before their runtime); it is left out
  when `__SANITIZE_THREAD__`/`__SANITIZE_ADDRESS__` is defined.  A
  sanitizer run where every case fails with rc -11 is this, not a bug.
- `gen_testdata.py --help` writes the corpus into `./--help`.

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

M10 (agreed with the user 2026-12-01), in this order, each with
regression cases, a fuzz option set and `make quick`; gate at the end:
1. `--merge` ✅ (merge.c, constrained tree; see "M10 result" in PLAN.md);
2. `--large` with `--add` ✅ (only the refusal was lifted);
3. `--auto` on >= 200000 sequences ✅ (parttree; checked by hand, see PLAN);
4. `--unalignlevel` / `--allowshift` ✅ (G-INS-1/i; see PLAN "M10 result").
The order is a judgement of how much each is used (no usage data).
Gate passed 2026-12-02; it found 5 bugs (4 older than M10: tbfast's
dynamic matrix on negative tree heights, guide trees from distances >= 999.9
where upstream crashes, all-gap alignments with addsingle, `--retree 0`
with `--anysymbol --keeplength --add`), all fixed; see "Gate" under
"M10 result" in PLAN.md.

M11 (user, 2026-12-02): `--addprofile` ✅ (see "M11 result" in PLAN.md;
`make quick` + 3300 fuzz cases, not a full gate).  Nothing is decided
after M11.

## Platforms (2026-12-02)

Target: the output equals upstream **on Linux x86-64** on every platform
(upstream built elsewhere differs itself).  What that took:
- `glibc_qsort()` (src/sort.c): glibc's top-down merge sort; parttree,
  direction and addsingle sort with ties / inconsistent comparators, and
  Windows' qsort made `parttree_p_large` differ;
- Windows: UCRT + `__USE_MINGW_ANSI_STDIO=1` (hat2/hat3 text round trips
  need correctly rounded printf/scanf), binary stdout, `NUL`, no
  `open_memstream`, `GetActiveProcessorCount`, 8 MiB stack (`make windows`
  cross-builds with Fedora's ucrt64-gcc; wine runs it);
- worker threads get 8 MiB stacks everywhere (macOS default 512 KiB);
- `target_clones` only on ELF (needs ifunc).
Verified: Windows binary under wine: corpus 132/132, all 21 fuzz sets
(100 each, seed 61) + 2 threaded identical; generic (no x86 asm/SIMD) and
`-funsigned-char` builds 132/132 + fuzz.  `tools/portcheck.sh pack` (Linux)
/ `check` (other machine, no upstream needed, see README) for the user's
Mac mini and Windows VM; not run there yet.  `make bundles`
(tools/mkbundle.py, tools/bundle/): standalone zip (Windows: cmafft.exe +
run_tests.bat) and tar.gz (macOS: src + build.sh + run_tests.sh), 2526
cases with expected outputs, no bash/python needed; wine's `fc` lacks
`/b` (CMAFFT_FC=fc to test the .bat there).  Remaining libm risk: `sin`
(FFT tables) and `log10` (JTT/TM matrices) may differ in the last bit.

## Other candidates (not decided)

- the remaining unsupported options listed under "State" (`--seed`,
  `--addtotop`/`--addtoroot`, `--compactmapout`, `--fastaparttree`,
  `--memsave`, `--text`, `--weighti`, ...); likely use: `--seed` > the
  rest;
- memory with many threads: refinement capped at 4 threads by default
  (`--threadit`, upstream min(N, 8)), except FFT-NS-i/NW-NS-i on
  alignments up to 2000 columns (8; see PLAN "M9 result"); the pairwise stage still grows
  ~9 MiB per thread; a memory-aware `--memsave`-like thread policy was
  discussed but not decided;
- `sp_intergroup_score` (~10% of x-INS-i/FFT-NS-i refinement) and
  `local_align` (L-INS pairwise) are the untouched hot spots.

Unverified: upstream's switch to the memsave aligner (`alg = 'M'`) is
global and stays on for the second guide tree of FFT-NS-2, while
`progressive.c` resets it per tree; a 3 x 31 kb + 5 x 600 test gave
identical output, so it may not be observable.
