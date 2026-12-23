"""Check the stable float assembly against an exact mpmath evaluation of the definition (W_n, G', D)."""
import sys, numpy as np
from mpmath import mp, mpf, sqrt
from sfs_fisher import gamma_prime
def W(n):
    R=[]
    for b in range(1,n):
        w={2:mpf(6)/(n+1)}
        if n>2: w[3]=mpf(30)*(n-2*b)/((n+1)*(n+2))
        for j in range(2,n-1): w[j+2]=-mpf((1+j)*(3+2*j)*(n-j))/(j*(2*j-1)*(n+j+1))*w[j]+mpf((3+2*j)*(n-2*b))/(j*(n+j+1))*w[j+1]
        R.append([w[m] for m in range(2,n+1)])
    return R
def exact(n):
    mp.dps=int(2.2*n+40); N=n-1; w=W(n); a=[mpf(m*(m-1))/2 for m in range(2,n+1)]
    G=[[1/(a[i]+a[j])**2 for j in range(N)] for i in range(N)]
    WG=[[mp.fsum(w[i][k]*G[k][j] for k in range(N)) for j in range(N)] for i in range(N)]
    return np.array([[float(mp.fsum(WG[i][k]*w[j][k] for k in range(N))*sqrt(mpf((i+1)*(j+1)))/2) for j in range(N)] for i in range(N)])
for n in map(int, sys.argv[1:] or [10,20,40,80]):
    A=exact(n); B=gamma_prime(n)
    ea=np.linalg.eigvalsh(A)[::-1]; eb=np.linalg.eigvalsh(B)[::-1]
    print(f"n={n} max|exact-float|/max={abs(A-B).max()/abs(A).max():.2e} "
          f"counts>1e-2,1e-4,1e-6 exact {[int((ea>x).sum()) for x in (1e-2,1e-4,1e-6)]} float {[int((eb>x).sum()) for x in (1e-2,1e-4,1e-6)]} "
          f"lam1 {ea[0]:.6f} {eb[0]:.6f}", flush=True)
