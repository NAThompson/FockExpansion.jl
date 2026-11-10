from wordpde4 import *
from sources import *
from export import export
import sys, time
wmax, deg, J, Jc, K = map(int, sys.argv[1:6])
letters = sys.argv[6].split(',')
prefix = sys.argv[7]
t = time.time()
S = System4(wmax, deg, J, Jc, K, letters=letters)
print("config", sys.argv[1:], "tuples", len(S.tuples), "top dim", len(S.top), "cols", S.ncol, "rows", len(S.rowidx), "nnz", len(S.ent), "build %.1fs" % (time.time() - t), flush=True)
jp0 = S.add_rhs(lift(const(Y40))); jp2 = S.add_rhs(lift(const(Y42)))
comb = wadd(wadd(wadd(const(pscale(pmul(S_,V_), -1/18)), const(pmul(Q_, padd(padd(pscale(S_,10), pscale(V_,15)), ONE, -6))), 1/90),
       wmulpoly(L0, padd(Y40, Y42, 4)), 1/54), WB, -7/90)
srcs = {'Q': const(Q_), 'sv': const(pmul(S_, V_)), 'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)), 'Y40L': wmulpoly(L0, Y40), 'Y42L': wmulpoly(L0, Y42), 'WA': WA, 'WB': WB, 'comb': comb}
jb = {k: S.add_rhs(lift(h)) for k, h in srcs.items() if all(len(a) + len(b) <= wmax for (a, b) in h)}
export(S, (jp0, jp2), jb, prefix)
