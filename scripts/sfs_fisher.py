"""Stable floating-point assembly of the log-time SFS Fisher matrix Gamma'_n.

Identity used (proved in paper/sfs-features.tex, Lemma 2):
  Gamma'_{bb'} = (sqrt(b b')/2) * int_0^inf phi_b(r) phi_b'(r) r dr,
  phi_b(r) = E[#lineages of the n-coalescent at time r subtending b leaves]
           = sum_k P(K_n(r)=k) g_b(k),  g_b(k) = k C(n-b-1,k-2)/C(n-1,k-1).
Hence Gamma' = D g X1 g^T D with X1 = int p(r)p(r)^T r dr, p the law of K_n(r).
X0 = int p p^T and X1 solve triangular Lyapunov equations
  Q X0 + X0 Q^T = -e_n e_n^T,   Q X1 + X1 Q^T = -X0,
whose back-substitution involves only sums of positive terms (no cancellation),
so double precision is accurate (checked against an exact mpmath evaluation of the definition).
"""
import numpy as np
from math import lgamma, log
from numba import njit


@njit(cache=False)  # no on-disk cache: runs from read-only copies
def _lyap(a, R):
    # solves (a_k+a_l) X_kl = a_{k+1} X_{k+1,l} + a_{l+1} X_{k,l+1} + R_kl,
    # indices 0..N-1 correspond to k = 2..n; a[N] := 0 (no state n+1).
    N = R.shape[0]
    X = np.zeros((N + 1, N + 1))
    for k in range(N - 1, -1, -1):
        for l in range(N - 1, k - 1, -1):
            v = R[k, l] + a[k + 1] * X[k + 1, l] + a[l + 1] * X[k, l + 1]
            v /= (a[k] + a[l])
            X[k, l] = v
            X[l, k] = v
    return X[:N, :N]


def gmatrix(n):
    """g[b-1, k-2] = k C(n-b-1,k-2)/C(n-1,k-1) for b=1..n-1, k=2..n."""
    G = np.zeros((n - 1, n - 1))
    for b in range(1, n):
        for k in range(2, n - b + 2):
            lg = (log(k) + lgamma(n - b) - lgamma(k - 1) - lgamma(n - b - k + 2)
                  - (lgamma(n) - lgamma(k) - lgamma(n - k + 1)))
            G[b - 1, k - 2] = np.exp(lg)
    return G


def gamma_prime(n):
    N = n - 1
    a = np.zeros(N + 1)
    a[:N] = [k * (k - 1) / 2.0 for k in range(2, n + 1)]
    R = np.zeros((N, N)); R[N - 1, N - 1] = 1.0
    X0 = _lyap(a, R)
    X1 = _lyap(a, X0)
    g = gmatrix(n)
    b = np.arange(1, n, dtype=float)
    d = np.sqrt(b / 2.0)
    return (d[:, None] * (g @ X1 @ g.T)) * d[None, :]


def K_kernel(N):
    b = np.arange(1, N + 1.0)
    return 2 * np.sqrt(np.outer(b, b)) / np.add.outer(b, b) ** 2


def Ktilde(N):
    b = np.arange(1, N + 1.0)
    s = np.add.outer(b, b)
    return 2 * np.sqrt(np.outer(b, b)) / (s * (s + 1))


def omega_eta(eta):
    """w>0 with 2 pi w / sinh(pi w) = eta (0<eta<2)."""
    from scipy.optimize import brentq
    return brentq(lambda w: 2 * np.pi * w / np.sinh(np.pi * w) - eta, 1e-12, 50)


def circulant_count(eta, L):
    """#{m in Z : khat(2 pi m / L) > eta}, khat(w)=2 pi w/sinh(pi w)."""
    w = omega_eta(eta)
    M = int(np.floor(w * L / (2 * np.pi)))
    # m with |2 pi m/L| < w  (strict, generic)
    return 2 * M + 1 if (2 * np.pi * M / L) < w else 2 * M - 1
