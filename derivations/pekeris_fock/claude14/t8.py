from wordsym import *
from sources import *
import sys, time, pickle, os
wmax, deg, J, Jc, K = map(int, sys.argv[1:6]); J4 = int(sys.argv[6]) if len(sys.argv) > 6 else 0
t = time.time()
bf = f"basis{wmax}.pkl"
if os.path.exists(bf):
    Bs = pickle.load(open(bf, 'rb'))
else:
    Bs = Basis(wmax, exact=(wmax <= 2)); pickle.dump(Bs, open(bf, 'wb'))
print("basis dims", [len(b) for b in Bs.B], "%.1fs" % (time.time() - t), flush=True)
S = SystemS(Bs, wmax, deg, J, Jc, K, J4)
print("config", sys.argv[1:], "top dim", len(S.top), "cols", S.ncol, "rows", len(S.rowidx), "build %.1fs" % (time.time() - t), flush=True)
def sym(h): return word4_to_sym(Bs, lift(h))
jp0 = S.add_rhs(sym(const(Y40))); jp2 = S.add_rhs(sym(const(Y42)))
comb = wadd(wadd(wadd(const(pscale(pmul(S_,V_), -1/18)), const(pmul(Q_, padd(padd(pscale(S_,10), pscale(V_,15)), ONE, -6))), 1/90),
       wmulpoly(L0, padd(Y40, Y42, 4)), 1/54), WB, -7/90)
srcs = {'1': const(ONE), 's': const(S_), 'Q': const(Q_), 'sv': const(pmul(S_, V_)), 'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)),
        'Y40L': wmulpoly(L0, Y40), 'Y42L': wmulpoly(L0, Y42), 'WA': WA, 'WB': WB, 'comb': comb}
jb = {k: S.add_rhs(sym(h)) for k, h in srcs.items() if all(len(a) + len(b) <= wmax for (a, b) in h)}
res, null, idx = analyse(S, jb, extra_unknown=(jp0, jp2))
names = [k for k in ['Qs', 'Qv', 'Y40L', 'Y42L', 'WB'] if k in res]
R = np.array([res[k][1] for k in names]).T
u, s, vt = np.linalg.svd(R, full_matrices=False)
print("sing of residual span", names, s); print(vt[-1])
print("%.1fs" % (time.time() - t))
