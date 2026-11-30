# cmafft

A single-binary C reimplementation of the [MAFFT](https://mafft.cbrc.jp/alignment/software/)
multiple sequence aligner. It keeps MAFFT's output byte for byte while removing
the shell-script driver, the helper programs, the temp files and the global state.

Status: **M0 (foundation)**. See [docs/PLAN.md](docs/PLAN.md).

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
