"""Self tests of sectors.py: Laplacians, harmonic spaces, exact S^5 integrals against 2D quadrature."""
import builtins
from sectors import *
import mpmath as mp
out = []
def print(*a):
    s = " ".join(str(x) for x in a); builtins.print(s); out.append(s)
print(lapS(r1), lapS(r12), sp.simplify(lapS(C12)), sp.simplify(lapS(RHO2)))
print(sp.simplify(lapP((sp.Integer(1), 0))[0]), [sp.simplify(c) for c in lapP((r1, sp.Integer(0)))])
H2 = harmonics("S", 2); H4 = harmonics("S", 4); P1 = harmonics("P", 1); P3 = harmonics("P", 3)
print(H2, len(H4), P1, len(P3))
# numeric check of sphere_int against 2D quadrature
mp.mp.dps = 15
def num(expr):
    f = sp.lambdify(R3, expr, "mpmath")
    def g(ph, tt):
        x, y = mp.cos(ph), mp.sin(ph)
        return f(x, y, mp.sqrt(max(1 - 2*x*y*tt, mp.mpf(0)) + mp.mpf(10)**-40)) * (x*y)**2
    return mp.quad(g, [0, mp.pi/4, mp.pi/2], [-1, 1])
for ex in [r12/r1*C12, r1/r12*C12, r12*r2, r12**3/r1*C12, C12**2, r1*r2]:
    print(ex, sphere_int(ex), mp.nstr(num(ex) - sp.N(sphere_int(ex), 20), 5))
open("out_sectors_check.txt", "w").write("\n".join(out) + "\n")
