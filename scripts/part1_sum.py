"""Part 1 of the HS lemma, computed: E1(n) = sum_b (b/2) sum_{k>=2} (h_b(k)-h0_b(k))^2 w_k, w_k = 4/(k(k-1)^2).
h_b(k) = k(k-1) n!/(n-b)! Gamma(n-b+k-1)/Gamma(n+k)  (paintbox, Kingman from infinity)
h0_b(k) = (k^2/n)(1+k/n)^{-(b+1)}. Also checks sum_k h_b(k)*2/(k(k-1)) = 2/b (time-integral identity)."""
import numpy as np
from scipy.special import gammaln
import sys
for n in [int(a) for a in sys.argv[1:]] or [10,100,1000]:
    k=np.arange(2, 200*n+2, dtype=float); w=4/(k*(k-1)**2); tot=0.0; errid=0.0
    for b in range(1,n):
        lh=np.log(k)+np.log(k-1)+gammaln(n+1)-gammaln(n-b+1)+gammaln(n-b+k-1)-gammaln(n+k)
        h=np.exp(lh); h0=k**2/n*np.exp(-(b+1)*np.log1p(k/n))
        tot+=b/2*np.sum((h-h0)**2*w)
        errid=max(errid, abs(np.sum(h*2/(k*(k-1)))*b/2-1))
    print(f"n={n} Part1 sum_b E1_b = {tot:.5f}   max_b |(b/2) int phi_b - 1| = {errid:.1e} (k-truncation)",flush=True)
