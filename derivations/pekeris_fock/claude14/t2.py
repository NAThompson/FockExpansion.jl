from sources import *
import numpy as np, sys, time, scipy.sparse as sp, scipy.linalg as sl
wmax=int(sys.argv[1]); deg=int(sys.argv[2])
t=time.time()
S = System(wmax, deg)
jp0 = S.add_source_column({('', ''): pscale(pmul(MFAC, pmul(S4D, Y40)), -1)})
jp2 = S.add_source_column({('', ''): pscale(pmul(MFAC, pmul(S4D, Y42)), -1)})
srcs = {'Q': const(Q_), 'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)), 'sv': const(pmul(S_, V_)),
        'Y40L': wmulpoly(L0, Y40), 'Y42L': wmulpoly(L0, Y42), 'WA': WA, 'WB': WB}
jb = {}
for k, h in srcs.items():
    jb[k] = S.add_source_column(S.rhs_poly(h))
M = S.matrix().tocsc()
n = jp2 + 1
A = M[:, :n]
print("shape", A.shape, "nnz", A.nnz, time.time()-t)
N = (A.T @ A).toarray()
w, Vv = np.linalg.eigh(N)
print("smallest eig", w[:40])
tol = 1e-9 * w[-1]
null = (w < tol).sum(); print("nullity", null, "next", w[null]/w[-1])
pos = w > tol
for k in srcs:
    b = M[:, jb[k]].toarray().ravel()
    g = A.T @ b
    x = Vv[:, pos] @ ((Vv[:, pos].T @ g) / w[pos])
    r = A @ x - b
    print(k, "resid", np.linalg.norm(r), "norm b", np.linalg.norm(b), "p0 p2", x[jp0], x[jp2])
print(time.time()-t)
