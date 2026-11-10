# small exact checks: zonal sources s, 1/s (need the denominator 1/s), weights 1 and 2
from wordpde4 import *
from sources import *
import sys
wmax, deg, J, Jc, K = map(int, sys.argv[1:6]); letters = sys.argv[6].split(',')
S = System4(wmax, deg, J, Jc, K, letters=letters)
print("config", sys.argv[1:], "tuples", len(S.tuples), "top dim", len(S.top), "cols", S.ncol)
jp0 = S.add_rhs(lift(const(Y40))); jp2 = S.add_rhs(lift(const(Y42)))
jb = {'1': S.add_rhs(lift(const(ONE))), 's': S.add_rhs(lift(const(S_))), 'sv': S.add_rhs(lift(const(pmul(S_, V_)))), 'Q': S.add_rhs(lift(const(Q_)))}
if J >= 0: jb['1/s'] = S.add_rhs(lift(const(ONE)), ex=e_(2))
analyse(S, jb, extra_unknown=(jp0, jp2))
