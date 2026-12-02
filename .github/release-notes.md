CMAFFT is a single-executable drop-in replacement for
[MAFFT](https://mafft.cbrc.jp/alignment/software/) 7.526 whose output is
byte-for-byte identical to MAFFT's (run on Linux), for every supported
option and every `--thread` count.

CMAFFT is an independent port, not an official MAFFT release. Please cite
MAFFT (Katoh & Standley 2013, *Mol. Biol. Evol.* 30:772-780) for the
algorithms.

## Changes since v7.526-1

Alignments and exit statuses are unchanged; both fixes concern runs that
went wrong without saying so.

- `--quiet` now shows the error when a run fails.  It still hides the
  progress messages, but MAFFT's `--quiet` (and v7.526-1) also discarded
  fatal errors, so a failed run printed nothing and only the exit status
  told.
- A `--thread` (`--threadtb`, `--threadit`) count above the number of cores
  is lowered to it.  Work space is allocated per thread up front, so e.g.
  `--thread 100000` used 18 GB of memory on a three-sequence input.

## Downloads

| file | platform |
|---|---|
| `cmafft-*-linux-x86_64.tar.gz` | Linux x86-64 (static, any distribution) |
| `cmafft-*-linux-arm64.tar.gz` | Linux arm64, e.g. Raspberry Pi 4/5, Graviton (static) |
| `cmafft-*-macos-arm64.tar.gz` | macOS 11 or newer on Apple Silicon |
| `cmafft-*-macos-x86_64.tar.gz` | macOS 11 or newer on Intel |
| `cmafft-*-windows-x86_64.zip` | Windows 10/11 x86-64 (static, no runtime needed) |

Each archive holds the `cmafft` executable, `LICENSE` and `README.md`.
`SHA256SUMS` lists the checksums. On macOS, a downloaded binary may need
`xattr -d com.apple.quarantine cmafft` before it runs (it is not signed).

## Highlights

- One executable: no shell script, helper programs or temporary files.
- Native Windows build.
- Faster than MAFFT 7.526: about 1.5-3x on one thread, 4-12x with
  `--thread 16` on BAliBASE and HomFam inputs, with output identical to
  the single-threaded run.
- Supported: FFT-NS-1/2, NW-NS, FFT-NS-i, NW-NS-i, L/G/E-INS-1/i, `--auto`,
  `--parttree`/`--dpparttree`, `--large`, `--add*` (incl. `--addprofile`,
  `--keeplength`, `--mapout`), `--merge`, `--adjustdirection(accurately)`,
  `--unalignlevel`/`--allowshift`, the scoring and output options. See the
  README for the list of options that are refused.

## Known issues

- Building from source with Apple clang 13 (Xcode 13) gives wrong DNA
  alignments when optimised. Use a newer Xcode. The macOS binary here is
  built with a current Apple clang and is not affected.
