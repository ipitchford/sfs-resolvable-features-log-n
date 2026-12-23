"""Plain guide: resolvable features ~ (w_eta/pi) ln n with eta = 2 z^2 / theta, theta = S / H_{n-1}
(S = expected number of segregating sites, z = required z-score per feature, here z = 1)."""
import numpy as np
from sfs_fisher import omega_eta, gamma_prime
H=lambda n: np.sum(1/np.arange(1,n))
print("rows: n ; cols: S = 1e3,1e4,1e5,1e6 ; entries: law (w_eta/pi) ln n  [exact count of Gamma'_n eigenvalues > eta for n<=1000]")
for n in (20,100,1000,10000,100000):
    ev=np.linalg.eigvalsh(gamma_prime(n)) if n<=1000 else None
    row=[]
    for S in (1e3,1e4,1e5,1e6):
        eta=2*H(n)/S
        law=omega_eta(eta)/np.pi*np.log(n)
        row.append(f"{law:5.1f}" + (f" [{int((ev>eta).sum())}]" if ev is not None else ""))
    print(f"n={n:>6}: "+"  ".join(row))
