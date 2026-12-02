# cmafft

A single-binary C reimplementation of the [MAFFT](https://mafft.cbrc.jp/alignment/software/)
multiple sequence aligner. It keeps MAFFT's output byte for byte while removing
the shell-script driver, the helper programs, the temp files and the global state.

New session? Start with [docs/HANDOVER.md](docs/HANDOVER.md).

Status: **M6 (threads) and the M7 real-data harness done**: FFT-NS-1/2, NW-NS, FFT-NS-i, NW-NS-i, L-INS-1/i, G-INS-1/i, E-INS-1/i, `--auto`, `--add`/`--addfragments`/`--addlong`/`--addfull` (with `--keeplength`), `--adjustdirection(accurately)`, `--anysymbol`/`--preservecase` and `--parttree`/`--dpparttree`, byte-identical to upstream MAFFT 7.526, no upstream code in `src/`. `--thread N` runs the expensive stages on N threads with output identical for every N (upstream `--thread 0` output). See [docs/PLAN.md](docs/PLAN.md).

## Setup

```sh
git clone https://gitlab.com/sysimm/mafft.git mafft-upstream
make -C mafft-upstream/core PREFIX=$PWD/ref install       # reference build
python3 -I tools/gen_testdata.py tests/data               # corpus (already committed)
tests/run_tests.sh -g ref/bin/mafft                       # oracle (already committed)
```

## Testing

```sh
tests/run_tests.sh              # test build/cmafft against tests/expected/
tests/run_tests.sh -k linsi -v  # only matching cases, show diffs
tools/trace_stages.sh           # per-stage upstream traces into build/trace/
tools/coverage.sh               # which upstream functions are actually used
```

Real data (BAliBASE 3, HomFam; downloaded into the git-ignored `bench/`):

```sh
python3 -I tools/realbench.py fetch                 # download + prepare inputs
make realcheck                                      # BAliBASE x 7 modes, identity only
python3 -I tools/realbench.py run --suite homfam --modes fftns2 --max-seqs 5000
                                                    # identity + wall time + peak memory
```

## License

Derived from MAFFT, Copyright (c) 2009 Kazutaka Katoh, BSD license. See
[LICENSE](LICENSE).

## Building

```sh
make            # builds build/cmafft
make test       # regression cases of the finished milestones
make unit       # differential tests against upstream's code (needs mafft-upstream/)
make quick      # inner loop (~20 s): regression cases + cached fixed-seed fuzz
make check      # regression + unit + random comparisons of every option set
make gate       # check + realcheck: run once per set of features
build/cmafft --clustalout input.fa > out.aln
```

## Other platforms

cmafft is plain C99 plus pthreads.  On x86-64 Linux it uses a few x86
instructions (SSE2, an AVX2 clone of one kernel, inline `maxsd`/`cmov`);
everywhere else the same code falls back to plain C (about 4% slower,
identical output).  The output is meant to equal upstream MAFFT **on Linux**
on every platform: cmafft carries its own copy of glibc's `qsort` order and
`rand()`, and needs a correctly rounded `printf`/`strtod`.  (Upstream
built on macOS or Windows is no reference: its own sort and printf differ.)

- **macOS** (Apple Silicon or Intel): Xcode command line tools, then `make`.
- **Linux on ARM**: `make`.  Keep `-ffp-contract=off` (in the Makefile):
  GCC fuses multiply-adds on ARM by default, which changes results.
- **Windows**: MSYS2, UCRT64 shell:
  `pacman -S make bc python mingw-w64-ucrt-x86_64-gcc`, then `make`
  (builds `build/cmafft.exe`: static, UCRT, C99 stdio, LF output).  Or
  cross-build on Linux: `make windows` (Fedora: `ucrt64-gcc`).  Use the
  UCRT toolchain, not the old MSVCRT one, and clone with line ends kept as
  they are (`.gitattributes` does this for the test files).

### Checking a platform

On Linux, with the oracle (`ref/bin/mafft`):

```sh
tools/portcheck.sh pack      # -> build/portpack.tar.gz (upstream's outputs)
```

Copy the checkout (or `git clone` + the pack into `build/`) to the other
machine and run there:

```sh
tools/portcheck.sh check     # make, regression corpus, 2100 fuzz cases
                             # (+ 500 with --thread 4) against the pack
```

It prints one line per set and ends with `PORTCHECK OK` or
`PORTCHECK FAILED` (exit status 0 / 1).  No upstream build is needed there.

Without a checkout, bash or python on the other machine: standalone
packages with the same cases (regression corpus + the pack's fuzz cases,
some again with `--thread 4`; 2526 in all) and upstream's expected outputs:

```sh
make bundles     # build/cmafft-windows-x86_64.zip: cmafft.exe + run_tests.bat
                 # build/cmafft-macos.tar.gz: src/ + build.sh + run_tests.sh
```

Windows: unzip, run `run_tests.bat` (cmd, compares with `fc /b`).  macOS:
`tar xzf`, `./build.sh` (Xcode command line tools), `./run_tests.sh`.  Both
end with `ALL IDENTICAL` and list differing cases in `out/results.txt`.
Made by `tools/mkbundle.py` from build/fuzz_cache (`make windows` needs the
MinGW UCRT cross compiler).
