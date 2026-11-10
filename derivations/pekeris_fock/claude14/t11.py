# full two-variable symbol class (16 letters, first entries regular at the base corner), weight 3, exported for spqr_solve.jl
from wordsym import *
from sources import *
from export import export
import sys, time
wmax, deg, J, Jc, K = map(int, sys.argv[1:6]); prefix = sys.argv[6]
t = time.time()
first = [i for i, l in enumerate(ALPH) if l not in (('f', 's'), ('e', 's'), ('p', 's'), ('x', 's'))]
Bs = Basis(wmax - 1, exact=True, first=first)
print("basis dims", [len(b) for b in Bs.B], "avg words per weight-%d element %.1f" % (wmax - 1, np.mean([len(w) for w in Bs.words[-1]])), "%.1fs" % (time.time() - t), flush=True)
S = SystemS(Bs, wmax, deg, J, Jc, K, pairtop=True)
print("config", sys.argv[1:], "top dim", len(S.top), "cols", S.ncol, "rows", len(S.rowidx), "nnz", len(S.ent), "build %.1fs" % (time.time() - t), flush=True)
def sym(h): return word4_to_sym(Bs, lift(h))
jp0 = S.add_rhs(sym(const(Y40))); jp2 = S.add_rhs(sym(const(Y42)))
comb = wadd(wadd(wadd(const(pscale(pmul(S_,V_), -1/18)), const(pmul(Q_, padd(padd(pscale(S_,10), pscale(V_,15)), ONE, -6))), 1/90),
       wmulpoly(L0, padd(Y40, Y42, 4)), 1/54), WB, -7/90)
srcs = {'Q': const(Q_), 'sv': const(pmul(S_, V_)), 'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)), 'Y40L': wmulpoly(L0, Y40), 'Y42L': wmulpoly(L0, Y42), 'WA': WA, 'WB': WB, 'comb': comb}
jb = {k: S.add_rhs(sym(h)) for k, h in srcs.items() if all(len(a) + len(b) <= wmax - 1 for (a, b) in h)}
export(S, (jp0, jp2), jb, prefix)
print("exported %.1fs" % (time.time() - t))
