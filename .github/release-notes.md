CMAFFT is a single-executable drop-in replacement for
[MAFFT](https://mafft.cbrc.jp/alignment/software/) 7.526 whose output is
byte-for-byte identical to MAFFT's (run on Linux), for every supported
option and every `--thread` count.

CMAFFT is an independent port, not an official MAFFT release. Please cite
MAFFT (Katoh & Standley 2013, *Mol. Biol. Evol.* 30:772-780) for the
algorithms.

## Changes since v7.526-2

Faster, with alignments and exit statuses unchanged (still identical to
MAFFT's, byte for byte).

- The all-pairs local alignment of L-INS-i (`--localpair`, and `--auto`
  when it picks L-INS-i) runs on vector instructions: AVX2 on x86-64
  processors that have it (chosen at run time; others run the
  plain code), NEON on arm64 (Apple Silicon, Raspberry Pi, Graviton).
- Iterative refinement (FFT-NS-i, L/G/E-INS-i) does less work per step.
- Repeated sequences are aligned once in the all-pairs stage.

One thread, CPU time, v7.526-2 -> v7.526-3:

| input | Intel i9-13900K | Raspberry Pi 5 |
|---|---|---|
| 180 ITS-like DNA sequences, L-INS-1 | 22.0 -> 2.0 s | 48.8 -> 10.3 s |
| the same, L-INS-i | 111.8 -> 49.3 s | 350.1 -> 188.4 s |
| BAliBASE BB30013 (protein), L-INS-1 | 6.8 -> 0.8 s | 14.6 -> 4.1 s |
| BB30013, L-INS-i | 14.1 -> 5.4 s | 44.0 -> 20.6 s |
| BB30013, G-INS-i | 8.9 -> 6.8 s | 36.9 -> 26.6 s |
| BB30013, FFT-NS-i | 10.4 -> 7.9 s | 44.0 -> 29.0 s |

BAliBASE 3, the 24 inputs with at least 80 sequences, total wall time on
the i9-13900K, v7.526-2 -> v7.526-3 (MAFFT 7.526 in brackets): L-INS-i
117.1 -> 45.3 s on one thread, 29.5 -> 18.9 s on 16 (190.8 s); G-INS-i
76.2 -> 59.8 s (176.7 s); FFT-NS-i 45.7 -> 36.3 s (77.8 s).

Setting `CMAFFT_NOSIMD=1` turns the vector code off (same output, slower).
The vector fill and the refinement ideas come from Josh Walker and Alan
Rockefeller's fork of MAFFT (github.com/joshuaowalker/mafft).

## Changes in v7.526-2

- `--quiet` now shows the error when a run fails (MAFFT's `--quiet`
  discards it).
- A `--thread` (`--threadtb`, `--threadit`) count above the number of cores
  is lowered to it.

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
