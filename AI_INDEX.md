# AI index

- title: How many features of population history can a site-frequency spectrum resolve? A logarithmic counting law for the log-time Fisher information
- author: Anonymous
- date: 2026-12-23
- field: population genetics; inverse problems; spectral theory
- object: Γ′_n = D^{−1/2} W_n G′ W_nᵀ D^{−1/2}, the log-time Fisher matrix of the expected SFS around a constant population (Poisson noise), with G′_{mk} = 1/(a_m + a_k)², D = diag(2/b) and a_m = m(m−1)/2
- main_theorem: for fixed η ∈ (0, 2), #{eig(Γ′_n) > η} = (ω_η/π) ln n + O((ln n)^{2/3}), where 2πω_η / sinh(πω_η) = η; for η > 2 the count is bounded
- key_lemma: ‖Γ′_n − 2√(bb′)/(b+b′)²‖_HS = O(1) uniformly in n
- status: full proof in paper, revised after adversarial review (gaps repaired); the absolute constant is not evaluated; the error exponent is not sharp (numerics suggest O(1)); constant deteriorates as η → 2
- classical_ingredients: the continuum counting law (McWhirter–Pike 1978 Mellin symbol; Bertero–Boccacci–Pike 1982 App. B Szegő-type count; Kac–Murdock–Szegő 1953); Kingman paintbox
- new_ingredients: the exact SFS reduction (Fisher/Gram identity; paintbox closed form E[h_b(K(r))]; uniform HS comparison) and hence the SFS theorem with its constant; stable double-precision assembly of Γ′_n
- numerics: counts at η = 1e-4: 5, 7, 9, 10, 12, 14 at n = 10, 40, 160, 400, 1600, 6400; law 3.07, 4.92, 6.77, 8.00, 9.85, 11.70
- practitioner_rule: η = 2 z² H_{n−1} / S (S = segregating sites); features ≈ (ω_η/π) ln n; about 1 extra feature per doubling of n
- related: doi:10.5281/zenodo.22029532; doi:10.5281/zenodo.24734348
- verify: ./verify.sh quick|full|big|exact400
- version: 0.1.0-candidate, doi:[10.5281/zenodo.25551231](https://doi.org/10.5281/zenodo.25551231)
- release_records: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) (what was replayed), [RESEARCH_GATES.json](RESEARCH_GATES.json) (dated prior-art searches and open limitations), [CITATION.cff](CITATION.cff); [SHA256SUMS](SHA256SUMS) lists every file except itself
