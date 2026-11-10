from wordpde2 import *
from sources import *
import sys, time
wmax, deg, J, K = map(int, sys.argv[1:5])
t = time.time()
S = System2(wmax, deg, J, K)
print("top basis dim", len(S.topbasis), "cols", S.ncol, time.time() - t)
jp0 = S.add_column(S.rhs(const(Y40))); jp2 = S.add_column(S.rhs(const(Y42)))
srcs = {'1': const(ONE), 's': const(S_), 'Q': const(Q_), 'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)), 'sv': const(pmul(S_, V_)),
        'Y40L': wmulpoly(L0, Y40), 'Y42L': wmulpoly(L0, Y42), 'WA': WA, 'WB': WB}
srcs['1/s'] = None
jb = {}
for k, h in srcs.items():
    if h is None:
        if J + 2 >= 1: jb[k] = S.add_column(S.rhs(const(ONE), j=1))
    else:
        jb[k] = S.add_column(S.rhs(h))
analyse(S, jb, extra_unknown=(jp0, jp2))
print(time.time() - t)
