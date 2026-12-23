# How many features of population history can a site-frequency spectrum resolve?

This bundle supports the paper `paper/sfs-features.pdf` (Anonymous, 23 December 2026).

## Main result

Linearise the expected site-frequency spectrum of n genomes around a constant population, with Poisson noise and log-time perturbations of relative size. The number N(η, n) of Fisher-information eigenvalues above η then satisfies

    N(η, n) = (ω_η/π) ln n + O((ln n)^{2/3}),   where 2πω_η / sinh(πω_η) = η,

for each fixed η in (0, 2). For η > 2, N(η, n) is bounded.

The proof shows that the Fisher matrix lies within a uniformly bounded Hilbert–Schmidt distance of 2√(bb′)/(b+b′)². That matrix is a truncated convolution in ln b with symbol 2πω/sinh(πω). The full proof is in the paper; it was revised after an adversarial review that found repairable gaps (floor-safe Chernoff bounds, fourth-moment tail, discrete sum estimates, μ_η for η ≥ 4/3). The absolute constant is not evaluated, and the exponent 2/3 is not sharp: the numerics suggest an O(1) error.

The continuum counting law is classical (McWhirter–Pike's Mellin diagonalisation; the Szegő-type theorem in Bertero–Boccacci–Pike, Appendix B). The new part is the exact SFS reduction and hence the theorem for the SFS with its constant.

## Reproducing the numbers

```
PYTHON=/path/to/python3 ./verify.sh quick      # 26 checks, ~10 s
PYTHON=/path/to/python3 ./verify.sh full       # + exact validation n<=200, counts n<=1600, Part-1 sums, plain guide
PYTHON=/path/to/python3 ./verify.sh big        # counts at n=3200, 6400 (~2.5 GB RAM)
PYTHON=/path/to/python3 ./verify.sh exact400   # exact mpmath check at n=400 (~40 min)
```

- **Requirements:** Python 3.11 or later with numpy, scipy, mpmath and numba. All runs are single-threaded.
- **Checking:** outputs are written to `out/` and compared with `expected/` by `compare.py`. Integers must match exactly. Floats must agree to a relative 1e-6. Timings are ignored.
- **`python -O`:** `verify.py` uses no `assert`, so it is safe under this flag.
- **Read-only copies:** numba is used without an on-disk cache, so the bundle runs from a read-only location.
- **Scope of the numerics:** every computation here is a finite-size sanity check; none proves a uniform-in-n statement.

## Contents

- `paper/`: LaTeX source and PDF.
- `verify.py`: a self-contained check of each lemma's numerical content. It covers the representation identity against the exact route, the kernel and symbol identities, the model Gram matrix, operator norms, the paintbox time-integral, the HS distances, counts against the law, and Monte Carlo sanity checks of the concentration bounds. Its docstring summarises the concentration bounds proved in the paper (Lemmas 5–7).
- `scripts/`:
  - `sfs_fisher.py`: the stable assembly of Γ′_n.
  - `validate_exact.py`: an exact multiprecision evaluation of the definition, compared with the stable assembly.
  - `counts.py`: eigenvalue counts against the law.
  - `part1_sum.py`: Part 1 of the HS lemma, computed.
  - `plain_guide.py`: the practitioner table.
- `expected/`: reference outputs. `part1_10_10000.txt` and `validate_exact_400.txt` come from longer runs.
- `CLAIM_BINDING.md`: maps each claim to its proof or computation.
- `AI_INDEX.md`: a machine-readable summary.
- `LICENSES.md`: licence terms.
- `SHA256SUMS`: checksums of every file.

Related releases: doi:10.5281/zenodo.22029532 (sfs-identifiability-audit) and doi:10.5281/zenodo.24734348 (integrated-hausdorff-moment-singular-values).

Version 0.1.0-candidate · doi:[10.5281/zenodo.25551231](https://doi.org/10.5281/zenodo.25551231) · author: Anonymous (Evidence Press) · release records: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [RESEARCH_GATES.json](RESEARCH_GATES.json), [CITATION.cff](CITATION.cff)
