"""Eigenvalue counts of Gamma'_n versus the law N ~ (w_eta/pi) ln n, and HS distances."""
import sys, time, numpy as np
from sfs_fisher import gamma_prime, K_kernel, Ktilde, omega_eta, circulant_count
etas=(1e-2,1e-4,1e-6)
ns=[int(x) for x in sys.argv[1:]] or [10,20,40,80,160,200,400,800,1600,3200]
print("eta, w_eta, slope w/pi:", [(e, round(omega_eta(e),5), round(omega_eta(e)/np.pi,5)) for e in etas])
for n in ns:
    t=time.time(); A=gamma_prime(n); K=K_kernel(n-1); Kt=Ktilde(n-1)
    e=np.linalg.eigvalsh(A)[::-1]; L=np.log(n)
    hsK=np.linalg.norm(A-K); hsKt=np.linalg.norm(A-Kt); hsKK=np.linalg.norm(K-Kt)
    cnt=[int((e>x).sum()) for x in etas]; law=[omega_eta(x)/np.pi*L for x in etas]
    circ=[circulant_count(x,L) for x in etas]
    eK=np.linalg.eigvalsh(K)[::-1]; cK=[int((eK>x).sum()) for x in etas]
    print(f"n={n} lnn={L:.3f} lam1={e[0]:.5f} counts={cnt} K={cK} law={[round(v,2) for v in law]} circ={circ} "
          f"diff={[c-round(v,2) for c,v in zip(cnt,law)]} ||G-K||F={hsK:.4f} ||G-Kt||F={hsKt:.4f} ||K-Kt||F={hsKK:.4f} {time.time()-t:.0f}s",flush=True)
