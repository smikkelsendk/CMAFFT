# cmafft

A single-binary C reimplementation of the [MAFFT](https://mafft.cbrc.jp/alignment/software/)
multiple sequence aligner. It keeps MAFFT's output byte for byte while removing
the shell-script driver, the helper programs, the temp files and the global state.

New session? Start with [docs/HANDOVER.md](docs/HANDOVER.md).

Status: **M6 (threads) done**: FFT-NS-1/2, NW-NS, FFT-NS-i, NW-NS-i, L-INS-1/i, G-INS-1/i, E-INS-1/i, `--auto`, `--add`/`--addfragments`/`--addlong`/`--addfull` (with `--keeplength`), `--adjustdirection(accurately)`, `--anysymbol`/`--preservecase` and `--parttree`/`--dpparttree`, byte-identical to upstream MAFFT 7.526, no upstream code in `src/`. `--thread N` runs the expensive stages on N threads with output identical for every N (upstream `--thread 0` output). See [docs/PLAN.md](docs/PLAN.md).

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

## License

Derived from MAFFT, Copyright (c) 2009 Kazutaka Katoh, BSD license. See
[LICENSE](LICENSE).

## Building

```sh
make            # builds build/cmafft
make test       # regression cases of the finished milestones
make unit       # differential tests against upstream's code (needs mafft-upstream/)
make check      # all of the above plus 600 random comparisons
build/cmafft --clustalout input.fa > out.aln
```
