# Claim binding

Each claim in the paper is listed with its support: **proved** (with its location in the paper), **exact** (multiprecision computation), **float** (double-precision computation, validated against exact) or **read** (taken from a source).

| # | Claim | Support | Where |
|---|---|---|---|
| 1 | Γ′_n = Gram matrix of F_b, with φ_b = Σ_m W_{bm} e^{−a_m r} = E[# lineages subtending b at time r] | proved; also exact/float agreement to 3.7e-13 at n = 10–400 | Lemma 2; `verify.py`, `expected/validate_exact_*.txt` |
| 2 | φ_b(r) = E[h_b(K(r))] (paintbox) | proved, using Kingman 1982 (read); time-integral identity checked as float | Lemma 3; `verify.py` |
| 3 | Gram(F⁰) = 2√(bb′)/((b+b′)(b+b′+1)); ‖K̃‖, ‖K‖ ≤ 2; ‖K − K̃‖²_HS ≤ ζ(3) − 1 | proved; quadrature (float) | Lemma 4; `verify.py` |
| 4 | Floor-safe Chernoff and tail bounds for Kingman's K(r): (C1) E[Y²∧4] ≤ 1152r, (C2), (C3), fourth moments | proved; Monte Carlo sanity check | Lemmas 5–7; `verify.py` |
| 5 | Σ_b ‖F_b − F⁰_b‖² ≤ C uniformly, hence ‖Γ′_n − K̃_n‖_HS ≤ C | proved (with sum–integral Lemma 8); Part 1 sum computed (0.587 at n = 10⁴); ‖Γ′ − K̃‖_F = 0.478 at n = 6400 (float, finite-size only) | Proposition 9; `part1_sum.py`, `counts.py` |
| 6 | K_n is HS-close to the truncated convolution A_L, L = ln n, which is HS-close to its circulant | proved | Lemmas 10–11 |
| 7 | Counting sandwich, N(η, n) = (ω_η/π) ln n + O_η((ln n)^{2/3}) for every fixed η ∈ (0, 2) (constant deteriorates as η → 2), and boundedness for η > 2 | proved (absolute constant not evaluated) | Theorem 1 |
| 8 | Count − law lies in [0.8, 2.8] for 10 ≤ n ≤ 6400 | float (assembly validated against exact up to n = 400); the suggested O(1) error is a conjecture, not proved | §6; `counts.py` |
| 9 | Slopes 0.81877, 1.33490, 1.83367 at η = 1e-2, 1e-4, 1e-6 | float root-finding | `counts.py`, `verify.py` |
| 10 | Classical status of the counting mechanism (KMS 1953; McWhirter–Pike 1978; Bertero–Boccacci–Pike 1982) | read in full during an AI-assisted adversarial review: MP diagonalise product-kernel transforms (symbol 2πω/sinh(πω)); BBP Appendix B states the Szegő-type count proportional to log γ. Not re-read for this draft (author's copy unreachable from this environment). The continuum counting law is classical. | §3 |
| 11 | SFS reduction (Fisher/Gram identity, paintbox closed form, uniform HS comparison) and the SFS theorem not found earlier | literature search (OpenAlex, arXiv, Hexagon, Zenodo, GitHub, web), 22–23 December 2026; absence of evidence only; no priority claim | §3 |
