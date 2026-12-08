"""Self-tests of aud_core: Laplacians against the Cartesian Laplacian of R^6; integrator against mpmath quadrature."""
import sympy as sp, mpmath as mp
from aud_core import *
X = sp.symbols("x1:4"); Y = sp.symbols("y1:4")
sub = {r1: sp.sqrt(sum(a*a for a in X)), r2: sp.sqrt(sum(b*b for b in Y)), r12: sp.sqrt(sum((a-b)**2 for a, b in zip(X, Y)))}
def lap6(F): return sum(sp.diff(F, v, 2) for v in X + Y)
pt = dict(zip(X + Y, [sp.Rational(n, d) for n, d in ((3,7),(-2,5),(4,9),(1,3),(5,8),(-7,6))]))
tests = [r1**3*r12/r2 + r12**3*r2, r1*r2*r12, r12**5/r1, sp.sqrt(r1 + r2*r12)]
for f in tests:
    d = sp.N((lap6(f.subs(sub)) - lapS(f).subs(sub)).subs(pt), 30)
    print("lapS vs Cartesian:", f, abs(d) < 1e-25)
for (f, g) in [(r1*r12, r2**2/r12), (r12**3, r1*r2)]:
    for i in range(2):
        cart = X[i]*f.subs(sub) + Y[i]*g.subs(sub)
        Lf, Lg = lapP((f, g))
        d = sp.N((lap6(cart) - X[i]*Lf.subs(sub) - Y[i]*Lg.subs(sub)).subs(pt), 30)
        print("lapP vs Cartesian:", (f, g), abs(d) < 1e-25)
mp.mp.dps = 25
def num(ex):
    fn = sp.lambdify((r1, r2, r12), ex, "mpmath")
    g = lambda ph, t: fn(mp.cos(ph), mp.sin(ph), mp.sqrt(1 - 2*mp.cos(ph)*mp.sin(ph)*t))*(mp.cos(ph)*mp.sin(ph))**2
    return mp.quad(g, [0, mp.pi/4, mp.pi/2], [-1, 1])
for ex in [sp.Integer(1), r12/r1, r1*C/r12, r12**3*C/r2, r1**3*r2/r12, C**2, r12*r2**3*(r1**2-r2**2)/r1]:
    e = sphere(ex); n = num(ex)
    print("sphere:", ex, "=", e, "  quad diff", mp.nstr(sp.N(e, 25) - n, 3))
