CMAFFT is a single-executable drop-in replacement for
[MAFFT](https://mafft.cbrc.jp/alignment/software/) 7.526 whose output is
byte-for-byte identical to MAFFT's (run on Linux), for every supported
option and every `--thread` count.

CMAFFT is an independent port, not an official MAFFT release. Please cite
MAFFT (Katoh & Standley 2013, *Mol. Biol. Evol.* 30:772-780) for the
algorithms.

## Changes since v7.526-5

Faster on long sequences and safer with threads; output unchanged.

- Merging large groups of long sequences (FFT-NS, `--auto` on whole
  genomes) no longer slows down quadratically with the length of the
  alignment. 4000 SARS-CoV-2 genomes, `--auto`, Intel i9-13900K:
  745 -> 339 s on one thread, 551 -> 154 s wall with `--thread 8`
  (MAFFT 7.526: 2129 s on one thread).
- L-INS-i, G-INS-i and E-INS-i on long sequences need large DP matrices
  for every thread (25 mitochondrial genomes, G-INS-i: ~4 GB per thread).
  CMAFFT now uses fewer threads than asked where they would not fit in
  half of the memory, instead of running out of it. On a Raspberry Pi 5
  (8 GB), `--thread 4` on those genomes peaks at 5 GB (before: ~17 GB).

## Changes in v7.526-5

- With `--thread N`, the guide tree of large inputs (thousands of
  sequences) is built in parallel. Output unchanged; one thread unchanged.
  HomFam ghf13 (12,607 sequences), `--auto --thread 8`, Intel i9-13900K:
  9.6 -> 7.8 s wall.

## Changes in v7.526-4

Faster again, with MAFFT's output unchanged, plus two bug fixes.

- G-INS-i and E-INS-i run their all-pairs alignment on the vector code
  (AVX2, NEON), and the iterative refinement steps are cheaper (on arm64
  too).
- Large inputs (FFT-NS-2, FFT-NS-i, `--auto` on thousands of sequences)
  compute their distances and guide trees with less work.
- Fixed: `--add` with long sequences (such as whole viral genomes) failed
  with "hairetsu ga kowareta (nglen)" where MAFFT succeeds.
- Fixed: `--addfragments`, `--addfull` and `--addlong` without a pair
  option (as with `--auto`) ignored `--thread`.
- Degenerate gap penalties, such as a positive `--gep` (a gap bonus):
  where MAFFT itself works on garbled distances or crashes, CMAFFT now
  stops with exit status 1 and says why, instead of reproducing the broken
  result (README: "Where MAFFT's own result is broken").

Real-world jobs on public data (`tools/worldbench.py` in the IMAFFT
repository), Intel i9-13900K, CPU time on one thread, v7.526-3 -> v7.526-4
(MAFFT 7.526 in brackets):

| job | v7.526-3 -> v7.526-4 | MAFFT |
|---|---|---|
| 50 SARS-CoV-2 genomes, `--auto` | 1.9 -> 1.7 s | 3.3 s |
| 4000 SARS-CoV-2 genomes, `--auto` | 1508 -> 765 s | 2129 s |
| 1000 16S rRNA, FFT-NS-i | 337 -> 76 s | 361 s |
| 300 fungal ITS, L-INS-i | 111 -> 57 s | 371 s |
| 25 mammal mitogenomes, G-INS-i | 198 -> 67 s | 576 s |
| 120 human kinase domains, E-INS-i | 125 -> 84 s | 450 s |
| HomFam ghf13 (12,607 sequences), `--auto` | 90 -> 27 s | 157 s |
| 4000 sequences `--add`ed to a curated alignment | 5.0 -> 2.8 s | 7.9 s |

Placing 2000 SARS-CoV-2 genomes on the reference (`--auto --keeplength
--addfragments`) with `--thread 8`: 37 -> 6.1 s wall (MAFFT 8.7 s).

BAliBASE 3, the 24 inputs with at least 80 sequences, total wall time on
one thread, v7.526-3 -> v7.526-4 (MAFFT 7.526 in brackets): `--auto`
31.9 -> 24.9 s (146.5 s), FFT-NS-i 36.3 -> 22.5 s (77.8 s), L-INS-i
45.3 -> 34.0 s (190.8 s), G-INS-i 59.8 -> 30.2 s (176.7 s), E-INS-i
120.6 -> 35.4 s (191.5 s).

## Changes in v7.526-3


Faster, with alignments and exit statuses unchanged.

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
- Faster than MAFFT 7.526: about 3.5-6x on one thread, 6-14x with
  `--thread 16` on BAliBASE inputs, with output identical to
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
