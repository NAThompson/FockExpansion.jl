"""(e) leading logs psi_(2p,p) = R2^p 1/p!, p <= 4, recomputed with aud_core; compared with ../out_leading_logs.txt."""
import re, sys, sympy as sp
from aud_core import *
Z = sp.Symbol("Z")
ref = {int(m.group(1)): sp.sympify(m.group(2), locals=dict(r1=r1, r2=r2, r12=r12, Z=Z))
       for m in re.finditer(r"p = (\d): psi_\(\d,\d\) = (.*)", open("../out_leading_logs.txt").read())}
h = sp.Integer(1)
for p in range(1, 5):
    n = 2 * p - 2
    u1 = phi1(h, "S", n)
    basis = harmonic_basis("S", n + 2)
    src = sadd(src2(u1, "Z1", "lam"), src2(u1, "Z2", "lam"))
    h = sp.expand(Z * comb([x / (2 * n + 8) for x in project(src, basis)], basis) / p)
    print(f"p = {p}: psi_({2*p},{p}) harmonic: {zero(lapS(h))}; equals out_leading_logs.txt: {zero(h - ref[p])}; nonzero: {not zero(h)}", flush=True)
