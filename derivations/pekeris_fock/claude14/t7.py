from sources import *
import numpy as np, sys
wmax=int(sys.argv[1]); deg=int(sys.argv[2])
S = System(wmax, deg, regular=False)
jp0 = S.add_source_column({('', ''): pscale(pmul(MFAC, pmul(S4D, Y40)), -1)})
jp2 = S.add_source_column({('', ''): pscale(pmul(MFAC, pmul(S4D, Y42)), -1)})
srcs = {'Q': const(Q_), 'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)), 'T2': const(pmul(Q_, S_))}
jb = {k: S.add_source_column(S.rhs_poly(h)) for k, h in srcs.items()}
# T2 = sigma s / xi : T2*S4D = 2 cos(2phi+2eta)^2 (sin 2phi - sin 2eta)
jb['T2'] = S.add_source_column(S.rhs_poly({('', ''): pscale(pmul(pmul(S_, S_), padd(sinp(1,0), sinp(0,1), -1)), 2)}, premult=True))
# sigma xi^3 = Q (1 - v), V1 xi^3 = 2 Q (1-v)/s : times S4D = 2 s sin(2phi-2eta)  -> 4 Q (1-v) sin(2phi - 2eta)
jb['T4'] = S.add_source_column(S.rhs_poly({('', ''): pscale(pmul(pmul(Q_, padd(ONE, V_, -1)), sinp(1, -1)), 4)}, premult=True))
M = S.matrix().tocsc(); n = jp2 + 1; A = M[:, :n]
N = (A.T @ A).toarray(); w, Vv = np.linalg.eigh(N); pos = w > 1e-10 * w[-1]
print("cols", n, "nullity", (~pos).sum())
for k in jb:
    b = M[:, jb[k]].toarray().ravel()
    x = Vv[:, pos] @ ((Vv[:, pos].T @ (A.T @ b)) / w[pos])
    print(k, np.linalg.norm(A @ x - b) / np.linalg.norm(b))
