# Release replay

The frozen candidate package (22 files plus its `SHA256SUMS`) was replayed once, from a fresh extraction of a ZIP of
those files, before the release was assembled. The released files differ from the replayed bytes only as follows: the DOI
and version were added to the date line of `paper/sfs-features.tex`, and `paper/sfs-features.pdf` was rebuilt from that
source with `latexmk -norc -pdf -halt-on-error` (13 pages; every label keeps its number and page); the DOI and links to the
release records were added to `README.md` and `AI_INDEX.md`; `SHA256SUMS` was regenerated and now lists every file except
itself. Added: this receipt, `RESEARCH_GATES.json`, `CITATION.cff`, `.zenodo.json` and `.github/workflows/verify.yml`
(records CC0-1.0; workflow MIT). No code and no expected output changed.

- Replayed ZIP: SHA-256 `e758372bca90a819d4c7bacc4058183de9c98c5e7697f37e66f24ad06275f2ff`.
- Started 2026-12-23T03:44:59Z; ended 2026-12-23T03:48:34Z (UTC).
- Machine: Apple M2 8 cores, 16 GB; one thread (OMP, OpenBLAS, MKL, vecLib and numba thread counts set to 1).
- Interpreter: CPython 3.13.5; numpy 2.4.4 scipy 1.17.1 mpmath 1.3.0 numba 0.65.0.
- Command: `PYTHON=<that interpreter> ./verify.sh full`.

## Results

1. `SHA256SUMS` matched all 22 listed files before the run.
2. `./verify.sh full` exited 0 after 213 s and ended with `VERIFY full: ALL MATCH`. It ran `verify.py` under `python -O`
   (the lemma-level checks), the comparison of the double-precision assembly with exact multiprecision arithmetic for
   n = 10 to 200, the eigenvalue counts for n = 10 to 1600, the Part 1 sums for n = 10, 100 and 1000 and the plain-guide
   table. `compare.py` compared every output with `expected/`: integers exactly, floats to a relative 1e-6, timing
   lines excluded. Peak resident memory 638 MB. The `big` (n = 3200, 6400) and `exact400` modes were not rerun; their
   recorded outputs are in `expected/`.
3. No Python file contains an `assert` statement, so no check can be disabled by `python -O`.
4. The LaTeX source was rebuilt on a separate extraction (pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026)); the rebuilt PDF has 13 pages and its text
   equals the text of the shipped candidate PDF.
5. The run changed no shipped file; it wrote its outputs to `out/`, which is not part of the release.

The computations are finite-size sanity checks. The theorem rests on the written proof in the paper.

## Other runs

- Research CI on GitHub (ubuntu-24.04, CPython 3.13.5, the same package versions) checks `SHA256SUMS` and runs
  `./verify.sh quick`; see the repository's Actions page.

This is a replay by the producer, not an independent reproduction.
