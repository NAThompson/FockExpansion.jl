# Four-family product class: solvability of the A5 sources and of V0/V1 x D^(1,2) (by constant sector); export for spqr_solve.jl
from wordpde4 import *
from sources import *
from sourcesD import VD_sources
from export import export
import sys, time
wmax, deg, J, Jc, K = map(int, sys.argv[1:6]); prefix = sys.argv[6]
letters = sys.argv[7].split(',') if len(sys.argv) > 7 else ('0scpm', '0scpm', '0scpm', '0sc')
t = time.time()
S = System4(wmax, deg, J, Jc, K, letters=letters)
print("config", sys.argv[1:], "tuples", len(S.tuples), "top dim", len(S.top), "cols", S.ncol, "rows", len(S.rowidx), "nnz", len(S.ent), "build %.1fs" % (time.time() - t), flush=True)
jp0 = S.add_rhs(lift(const(Y40))); jp2 = S.add_rhs(lift(const(Y42)))
comb = wadd(wadd(wadd(const(pscale(pmul(S_,V_), -1/18)), const(pmul(Q_, padd(padd(pscale(S_,10), pscale(V_,15)), ONE, -6))), 1/90),
       wmulpoly(L0, padd(Y40, Y42, 4)), 1/54), WB, -7/90)
srcs = {'Q': const(Q_), 'sv': const(pmul(S_, V_)), 'Qs': const(pmul(Q_, S_)), 'Qv': const(pmul(Q_, V_)), 'Y40L': wmulpoly(L0, Y40), 'Y42L': wmulpoly(L0, Y42), 'WA': WA, 'WB': WB, 'comb': comb}
jb = {k: S.add_rhs(lift(h)) for k, h in srcs.items()}
VD = VD_sources()
for (vn, j, cn), h in sorted(VD.items()):
    jb["%s*D%d[%s]" % (vn, j, cn)] = S.add_rhs(h, premult=True)
if prefix == 'eigh':
    res, null, idx = analyse(S, jb, extra_unknown=(jp0, jp2), tol=1e-11)
    print('%.0fs' % (time.time() - t))
else:
    export(S, (jp0, jp2), jb, prefix)
