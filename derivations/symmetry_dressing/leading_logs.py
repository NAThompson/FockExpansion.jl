"""Leading logarithms of the S-wave Fock solution Phi(1):  psi_(2p,p) = R2^p 1 / p!   (N^p != 0).

Only the pairs Z1 lam, Z2 lam contribute to R2 (the others have log-free solutions: one centre, or two commuting
centres).  Z1 = Z2 = Z, lam = 1.  Exact (rationals and pi).  Known: p = 1 (Fock), p = 2 (Liverts-Barnea).
"""
import sys
import sympy as sp
from sectors import *
from dressing import phi1, source2

Z = sp.symbols("Z")
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3
out = []
def say(s):
    print(s, flush=True); out.append(s)

def R2cross(h, n):
    u1 = phi1(h, "S", n)
    basis = harmonics("S", n + 2)
    src = add(source2(u1, "Z1", "lam"), source2(u1, "Z2", "lam"))
    co = project(src, basis)
    return mul(Z / (2 * n + 8), lincomb(co, basis))

h = sp.Integer(1)
for p in range(1, PMAX + 1):
    h = sp.expand(R2cross(h, 2 * p - 2) / p)
    hs = sp.factor(sp.together(h))
    nrm = sp.sqrt(sphere_int(h * h) / sphere_int(sp.Integer(1)))
    say(f"p = {p}: psi_({2*p},{p}) = {hs}")
    say(f"        rms on S^5 at Z = 2: {sp.N(nrm.subs(Z, 2), 12)}   (non-zero: N^{p} != 0)")
open(f"out_leading_logs.txt", "w").write("\n".join(out) + "\n")
