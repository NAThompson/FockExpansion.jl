from wordpde2 import *
from sources import *
import sys, time
wmax, deg, J, K = map(int, sys.argv[1:5])
t = time.time()
S = System2(wmax, deg, J, K)
print("config", sys.argv[1:5], "top basis dim", len(S.topbasis), "cols", S.ncol, flush=True)
jp0 = S.add_column(S.rhs(const(Y40))); jp2 = S.add_column(S.rhs(const(Y42)))
comb = wadd(wadd(wadd(const(pscale(pmul(S_,V_), -1/18)), const(pmul(Q_, padd(padd(pscale(S_,10), pscale(V_,15)), ONE, -6))), 1/90),
       wmulpoly(L0, padd(Y40, Y42, 4)), 1/54), WB, -7/90)
srcs = {'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)), 'Y40L': wmulpoly(L0, Y40), 'Y42L': wmulpoly(L0, Y42), 'WA': WA, 'WB': WB, 'comb': comb}
jb = {k: S.add_column(S.rhs(h)) for k, h in srcs.items()}
res, null, idx = analyse(S, jb, extra_unknown=(jp0, jp2))
R = np.array([res[k][1] for k in ['Qs', 'Qv', 'Y40L', 'Y42L', 'WB']]).T
u, s, vt = np.linalg.svd(R, full_matrices=False)
print("sing of residual span", s); print(vt[-1])
print(time.time() - t)
