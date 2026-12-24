# CMAFFT Web

[CMAFFT](../README.md) (MAFFT 7.526 as a single C program) compiled to
WebAssembly, with a static web page around it: paste or open sequences,
pick a strategy, align, look at the result in a viewer and download it.

- **Same output as MAFFT.** The page runs the CMAFFT source unchanged;
  its alignments, guide trees and maps are byte-for-byte those of native
  CMAFFT and so of MAFFT 7.526 (see [Testing](#testing)).
- **Runs locally.** Everything happens in the browser; sequences are never
  uploaded. A static host is all it needs.
- **Threads** where the page is cross-origin isolated (see
  [Threads](#threads)); otherwise a single-threaded build.

## Building

Needs [Emscripten](https://emscripten.org/docs/getting_started/downloads.html)
4.0 or later (built and tested with 7.0.5). In the top directory:

```sh
source ~/emsdk/emsdk_env.sh
make web        # web/cmafft-st.{js,wasm}, web/cmafft-mt.{js,wasm}, web/version.js
make serve      # http://127.0.0.1:8000
```

`web/` is then the whole site (about 1.2 MB). Pages opened as `file://`
cannot start the aligner's worker: use a web server.

`make web` also writes `web/version.js`: the CMAFFT revision the build is made
from (`git describe` of the checkout, commit and date), its GitHub address
and the Emscripten version. The page shows it in the footer and links the
header's *Source* button to that revision: a release (`v7.526-6`) links to
its release page; a build past a release, or with uncommitted changes in the
checkout, says so.

## The page

1. **Sequences**: paste FASTA, open or drop a file, or load an example.
   Files over 1 MB stay out of the text box.
2. **Options**: strategy (Auto, FFT-NS-1/2, FFT-NS-i, NW-NS-2, L-INS-i,
   G-INS-i, E-INS-i, PartTree), sequence type, output format (FASTA,
   CLUSTAL, PHYLIP), order, threads; under *More options* refinement
   iterations, gap penalties, scoring matrices, reverse-complement
   adjustment, `--treeout`, `--preservecase`, `--anysymbol` and free-form
   extra options; under *Add sequences* `--add`, `--addfragments`,
   `--addlong`, `--addfull` with `--keeplength` and `--mapout`. The
   equivalent command line is shown live. Options are remembered
   (sequences are not).
3. **Run**: a progress log streams MAFFT's messages; *Cancel* stops the run
   at once. Ctrl+Enter starts it.
4. **Alignment viewer**: canvas-based and virtualised, so alignments with
   thousands of rows and columns scroll smoothly. Colour by residue class
   (Clustal), nucleotide, hydrophobicity or identity to the consensus;
   zoom from letters down to a one-pixel-per-residue overview; ruler,
   consensus and conservation bar; hover for sequence, column and residue
   number; click names to highlight rows; jump to a column.
5. **Downloads**: the alignment exactly as cmafft wrote it, a FASTA
   conversion of CLUSTAL/PHYLIP output, the guide tree (`--treeout`), the
   insertion map (`--mapout`) and the log; or copy to the clipboard.

*Open an existing alignment in the viewer* (page footer) views a FASTA,
CLUSTAL or PHYLIP alignment without aligning.

## Threads

Browsers only give WebAssembly threads (SharedArrayBuffer) to
*cross-origin isolated* pages, served with

```
Cross-Origin-Opener-Policy: same-origin
Cross-Origin-Embedder-Policy: require-corp
```

`tools/serve.py` sends them. On hosts where you cannot set headers (GitHub
Pages and the like), `web/coi.js` installs a small service worker that adds
them and reloads the page once. Where neither works the page uses the
single-threaded build; the badge top right says which one runs. As with
native CMAFFT, the output does not depend on the number of threads.

Timings on an i9-13900K, 3,000 protein sequences (~300 residues), FFT-NS-2:

| | 1 thread | 8 threads |
|---|---|---|
| native CMAFFT | 3.3 s | 0.75 s |
| browser (Chrome), Emscripten 7.0.5 | 5.6 s | 2.0 s |
| browser (Chrome), Emscripten 3.1.55 | 6.2 s | 2.1 s |

Expect the browser to be about 2x slower than native on one thread; with
threads the gap is larger for some stages.

## How it works

- `Makefile` (`make web`): two Emscripten builds of the CMAFFT sources, both
  `-ffp-contract=off` (as CMAFFT's own build: no fused multiply-add, so the
  floating-point results stay MAFFT's) and `-msimd128` (auto-vectorisation,
  which cannot reorder floating-point operations without fast-math, so it
  does not change results). The threaded build runs `main()` on a thread of
  its own (`PROXY_TO_PTHREAD`): otherwise every progress message written by
  a worker thread waits for the busy main thread, and the threads queue up
  on the stderr lock (that halved the speed with 8 threads).
- `web/runner.js`: one run in a fresh WebAssembly instance; inputs go to
  an in-memory file system, stdout is captured byte for byte, and files the
  run writes (`.tree`, `.map`) are returned.
- `web/worker.js`: the page starts a Web Worker per run and terminates it
  afterwards (with any thread workers), which makes Cancel immediate and
  gives the memory back. Emscripten 4 and later start the threaded build's
  thread workers from the script that loaded it, i.e. `worker.js`, under
  the name `em-pthread`; `worker.js` then only loads `cmafft-mt.js`, which
  starts the thread.
- `web/app.js`, `web/viewer.js`, `web/formats.js`: the page, the viewer,
  FASTA/CLUSTAL/PHYLIP reading.

## Testing

```sh
make test-web             # the regression corpus (143 cases), both builds
node tests/web_run.mjs --build mt --threads 8 -k 'linsi' -v   # a selection
make bundles && node tests/web_run.mjs --bundle build/bundle/cmafft-macos   # ~2,500 cases
```

`tests/web_run.mjs` runs the cases in node the way the page runs them
(fresh instance, in-memory files, `runner.js`) and compares stdout, exit
status and tree/map files byte for byte with MAFFT's expected outputs.
(`make bundles` needs the upstream build, see the main README.)

Results with Emscripten 7.0.5 and CMAFFT v7.526-6:

- corpus: 143/143 identical, single-threaded and with `--thread 4`;
- bundle (2,559 cases: the corpus plus random cases over all option sets):
  identical to native CMAFFT in all 2,559 cases, single-threaded, as
  given, and with `--thread 4` forced on every case. (89 of them differ
  from the bundle's expected outputs for native CMAFFT too: the bundle
  predates the current CMAFFT sources.)
- in Chrome, through the page: L-INS-i, CLUSTAL output with `--treeout`,
  and `--add --keeplength` byte-identical to native CMAFFT, threaded and
  single-threaded.

## Licence

BSD 3-Clause, as CMAFFT and MAFFT. Please cite MAFFT (Katoh & Standley 2013,
*Mol. Biol. Evol.* 30:772-780). `web/examples/rhodopsin.fa` is MAFFT's
sample input; `web/examples/dna.fa` is a synthetic test set from CMAFFT.
