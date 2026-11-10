from sources import *
import numpy as np, sys, time
wmax=int(sys.argv[1]); deg=int(sys.argv[2])
S = System(wmax, deg)
jp0 = S.add_source_column({('', ''): pscale(pmul(MFAC, pmul(S4D, Y40)), -1)})
jp2 = S.add_source_column({('', ''): pscale(pmul(MFAC, pmul(S4D, Y42)), -1)})
srcs = {'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)), 'Y40L': wmulpoly(L0, Y40), 'Y42L': wmulpoly(L0, Y42), 'WB': WB}
comb = wadd(wadd(wadd(const(pscale(pmul(S_,V_), -1/18)), const(pmul(Q_, padd(padd(pscale(S_,10), pscale(V_,15)), ONE, -6))), 1/90),
       wmulpoly(L0, padd(Y40, Y42, 4)), 1/54), WB, -7/90)
srcs['comb'] = comb
jb = {k: S.add_source_column(S.rhs_poly(h)) for k, h in srcs.items()}
M = S.matrix().tocsc(); n = jp2 + 1; A = M[:, :n]
N = (A.T @ A).toarray(); w, Vv = np.linalg.eigh(N); pos = w > 1e-9 * w[-1]
R = []
for k in srcs:
    b = M[:, jb[k]].toarray().ravel()
    x = Vv[:, pos] @ ((Vv[:, pos].T @ (A.T @ b)) / w[pos])
    r = A @ x - b; R.append(r)
    print(k, np.linalg.norm(r), np.linalg.norm(b))
R = np.array(R[:5]).T
u, s, vt = np.linalg.svd(R, full_matrices=False)
print("sing", s); print(vt)
