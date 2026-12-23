"""verify.py -- reproducible checks for paper/sfs-features.tex (safe under python -O: no assert statements).
Run: OMP_NUM_THREADS=1 $PYTHON -O verify.py   (about 10 s, 0.7 GB; or ./verify.sh quick)

The numerical checks below are finite-size sanity checks only. They do not prove any
uniform-in-n statement; the proofs are in paper/sfs-features.tex (Lemmas 5-7 give the
floor-safe Chernoff and tail bounds, Proposition 9 the uniform Hilbert-Schmidt bound).
Lemmas 5-6 summary (Kingman from infinity, S_m = sum_{j>m} T_j, T_j ~ Exp(j(j-1)/2)):
  P(S_m >= 2/m + t) <= exp(-min(m^3 t^2/16, m^2 t/8)),  P(S_m <= 2/m - t) <= exp(-m^3 t^2/8);
  for r <= 1/2 and Y = rK(r)/2 - 1: P(Y > x) <= exp(-x^2/(576 r)) (0 < x <= 2; trivial for x <= r),
  P(Y < -x) <= exp(-x^2/(256 r)) (x > 0), P(Y > x) <= exp(-(1+x)/(64 r)) (x >= 2);
  hence E[Y^2 ^ 4] <= 1152 r for all r > 0 and P(K < 2/(er)) <= e^{1/128} exp(-1/(256 r)).
Section 6 checks these bounds by Monte Carlo as a sanity test only.
"""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "scripts"))
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln
from sfs_fisher import gamma_prime, K_kernel, Ktilde, omega_eta, circulant_count

FAIL = []
def check(name, ok, info=""):
    print(("PASS " if ok else "FAIL ") + name + ("  " + info if info else ""), flush=True)
    if not ok: FAIL.append(name)

# 1. stable assembly == exact mpmath evaluation of the definition (n = 20, 40)
from mpmath import mp, mpf, sqrt as msqrt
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
    return np.array([[float(mp.fsum(WG[i][k]*w[j][k] for k in range(N))*msqrt(mpf((i+1)*(j+1)))/2) for j in range(N)] for i in range(N)])
for n in (20, 40):
    A=exact(n); B=gamma_prime(n); rel=abs(A-B).max()/abs(A).max()
    check(f"Lemma 1 identity, n={n}", rel<1e-12, f"rel err {rel:.1e}")

# 2. kernel facts: 2 int p(x)p(x+s)dx = (1/2)sech^2(s/2); FT = 2 pi w/sinh(pi w)
p=lambda x: np.exp(-x-np.exp(-x))
for s in (0.0, 0.7, 3.0):
    v=2*quad(lambda x:p(x)*p(x+s),-40,60,limit=200)[0]
    check(f"Gumbel autocorrelation s={s}", abs(v-0.5/np.cosh(s/2)**2)<1e-10, f"{v:.12f}")
for w in (0.5, 2.0):
    v=quad(lambda s:0.5/np.cosh(s/2)**2*np.cos(w*s),-80,80,limit=400)[0]
    check(f"symbol at w={w}", abs(v-2*np.pi*w/np.sinh(np.pi*w))<1e-8, f"{v:.10f}")

# 3. Gram of model F0_b equals Ktilde (quadrature), Schur bound ||Ktilde||<=2, ||K||<=2
n=50
for (b,c) in ((1,1),(3,7),(20,45)):
    f=lambda y: (y**2/n)**2*(1+y/n)**(-(b+1))*(1+y/n)**(-(c+1))  # h0_b h0_c at y
    v=np.sqrt(b*c)/2*quad(lambda y: (y**2/n)*(1+y/n)**(-(b+1))*(y**2/n)*(1+y/n)**(-(c+1))*4*y**-3,0,np.inf,limit=400)[0]
    check(f"Gram(F0)=Ktilde ({b},{c})", abs(v-2*np.sqrt(b*c)/((b+c)*(b+c+1)))<1e-9, f"{v:.10f}")
nk=np.linalg.norm(Ktilde(2000),2); nK=np.linalg.norm(K_kernel(2000),2)
check("||Ktilde||<=2, ||K||<=2 (N=2000)", nk<=2 and nK<=2, f"{nk:.5f} {nK:.5f}")

# 4. paintbox time integral: (b/2) sum_k h_b(k) E T_k = 1 exactly (telescoping); finite-k check
n=30; k=np.arange(2,10**6,dtype=float); worst=0
for b in range(1,n):
    h=np.exp(np.log(k)+np.log(k-1)+gammaln(n+1)-gammaln(n-b+1)+gammaln(n-b+k-1)-gammaln(n+k))
    worst=max(worst,abs(b/2*np.sum(h*2/(k*(k-1)))-1))
check("paintbox: int phi_b = 2/b (n=30, k<1e6)", worst<1e-4, f"max dev {worst:.1e}")

# 5. finite-size HS sanity checks (three sizes cannot prove uniformity); counts vs law; circulant
prev=None
for n in (100,400,1600):
    A=gamma_prime(n); e=np.linalg.eigvalsh(A)
    d=np.linalg.norm(A-Ktilde(n-1)); dK=np.linalg.norm(A-K_kernel(n-1))
    cnt=[int((e>x).sum()) for x in (1e-2,1e-4,1e-6)]
    law=[omega_eta(x)/np.pi*np.log(n) for x in (1e-2,1e-4,1e-6)]
    off=[c-l for c,l in zip(cnt,law)]
    check(f"n={n} ||G'-Kt||_F<0.5, ||G'-K||_F<0.55", d<0.5 and dK<0.55, f"{d:.4f} {dK:.4f}")
    check(f"n={n} counts-law in [0,3]", all(0<=o<=3 for o in off), f"counts {cnt} law {[round(x,2) for x in law]}")
check("slope w_eta/pi at 1e-4 = 1.33490", abs(omega_eta(1e-4)/np.pi-1.33490)<1e-5)
check("circulant count at eta=1e-4, L=ln 400 = 7", circulant_count(1e-4,np.log(400))==7)

# 6. Monte Carlo sanity of Lemma 4 (Kingman from infinity truncated at 4000 lineages)
rng=np.random.default_rng(1); J=4000; a=np.arange(2,J+1)*(np.arange(2,J+1)-1)/2.0
T=rng.exponential(1/a,size=(4000,J-1))           # T_j for j=2..J
S=np.cumsum(T[:,::-1],axis=1)[:,::-1]           # S[:,i] = time when count drops to j-1 = sum_{l>=j} T_l
def Kat(r): return 1+(S>r).sum(axis=1)           # number of blocks at time r
for r in (0.01,0.05,0.2):
    K=Kat(r); y=r*K/2-1; G=np.abs(np.log(r*K/2))<=1
    check(f"MC r={r}: E[Y^2 ^ 4] <= 1152 r (observed also <= r)", np.mean(np.minimum(y**2,4))<=r, f"{np.mean(np.minimum(y**2,4)):.2e}")
    check(f"MC r={r}: P(K<2/(er)) <= e^(1/128)exp(-1/(256r)), P(K>2e/r) <= exp(-(e-1)^2/(576r))",
          np.mean(K<2/(np.e*r))<=np.exp(1/128-1/(256*r))+0.01 and np.mean(K>2*np.e/r)<=np.exp(-(np.e-1)**2/(576*r))+0.01,
          f"{np.mean(K<2/(np.e*r)):.3f} {np.mean(K>2*np.e/r):.3f}")

print("ALL PASS" if not FAIL else f"{len(FAIL)} FAILED: {FAIL}")
sys.exit(1 if FAIL else 0)
