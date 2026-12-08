"""Audit of Theorem 1(a),(b): first-order formulas, re-derived from the logarithmic primitives W_j.
Run: ~/.venvs/sao/bin/python a1_first_order.py > out_a1_first_order.txt
"""
import random
import sympy as sp
import mpmath as mp
from core import *

mp.mp.dps = 40
random.seed(20261207)
Z1, lam = sp.Rational(7, 3), sp.Rational(-5, 4)        # generic couplings, to catch coupling/sign slips
A, B = nuc1(-Z1), ee(lam)
terms = [A, B]


def rpoint():
    c = lambda: mp.mpc(random.randint(-30, 30), random.randint(-30, 30)) / random.randint(7, 19)
    return [c() for _ in range(6)], [c() for _ in range(6)]


def ev(expr, q, p):
    sub = dict(zip(XS, q + p))
    f = sp.lambdify(XS, [T.Q for T in terms] + [T.al for T in terms] + [T.B for T in terms], "mpmath")
    vals = f(*q, *p)
    n = len(terms)
    args = list(q) + list(p)
    extra = []
    for i, T in enumerate(terms):
        R, S, Bv = mp.sqrt(vals[i]), mp.sqrt(vals[n + i]), vals[2 * n + i]
        extra += [R, S, mp.log((Bv + S * R) / (Bv - S * R))]
    syms = XS + sum([[T.R, T.S, T.LG] for T in terms], [])
    return sp.lambdify(syms, expr, "mpmath")(*args, *extra)


def maxabs(expr, n=3):
    return max(abs(ev(expr, *rpoint())) for _ in range(n))


print("== D W_j = V_j (off the shell) ==")
for T in terms:
    print(f"  {T.name}: max|D W - V| = {mp.nstr(maxabs(Dflow(T.W, terms) - T.V), 3)}")

Lx, Ly, Lz = sp.symbols("Lx Ly Lz")
Ls = sp.Matrix([Lx, Ly, Lz])
fs = {
    "p1x": p1[0],
    "Lz p1x + (p1.p2) p2y": Lz * p1[0] + p1.dot(p2) * p2[1],
    "Ly^2 p1z/(p2.p2) + sqrt(p1.p1 + Lx p2z)": Ly**2 * p1[2] / p2.dot(p2) + sp.sqrt(p1.dot(p1) + Lx * p2[2]),
    "(p1 x p2).L / |p1 x p2|": p1.cross(p2).dot(Ls) / sp.sqrt(p1.cross(p2).dot(p1.cross(p2))),
}
subL = dict(zip(Ls, Lvec))
print("\n== Theorem 1(b): {f, W_j} against the closed forms; D s1 = {f, V} + (i/2) Lap_q f off the shell ==")
l1 = q1.cross(p1)
qr, v = q1 - q2, p1 - p2
m = qr.cross(v)
for name, fL in fs.items():
    f = fL.subs(subL)
    u = sp.Matrix([sp.diff(fL, x) for x in p1]).subs(subL)
    w = sp.Matrix([sp.diff(fL, x) for x in p2]).subs(subL)
    om = u - w
    s1, c1 = first_order(f, A, terms)
    s12, c12 = first_order(f, B, terms)
    cf1 = -Z1 * (q1.cross(u)).dot(l1) / (l1.dot(l1) * A.R)
    cf12 = lam * (qr.cross(om)).dot(m) / (m.dot(m) * B.R)
    lap = sum(sp.diff(f, x, 2) for x in QS)
    quant = sp.I / 2 * lap * q1.dot(p1) / p1.dot(p1)
    full = s1 + s12 + quant
    resid = Dflow(full, terms) - br(f, A.V + B.V, terms) - sp.I / 2 * lap
    print(f"  f = {name}")
    print(f"     D f = {mp.nstr(maxabs(Dflow(f, terms)), 3)};  log coefficient in {{f,W1}}, {{f,W12}}: {mp.nstr(maxabs(c1), 3)}, {mp.nstr(maxabs(c12), 3)}")
    print(f"     |{{f,W1}} - closed form| = {mp.nstr(maxabs(s1 - cf1), 3)};  |{{f,W12}} - closed form| = {mp.nstr(maxabs(s12 - cf12), 3)}")
    print(f"     |D s1 - {{f,V}} - (i/2) Lap_q f| = {mp.nstr(maxabs(resid), 3)};  D(Lap_q f) = {mp.nstr(maxabs(Dflow(lap, terms)), 3)}")

print("\n== Runge-Lenz: f = (p1 x l1)_k (Z1 only) gives -Z1 q1_k/r1 ==")
for k in range(3):
    f = p1.cross(l1)[k]
    s1, c1 = first_order(f, A, terms)
    print(f"  k = {k}: |{{f,W1}} + Z1 q1_k/r1| = {mp.nstr(maxabs(s1 + Z1 * q1[k] / A.R), 3)}, log coeff {mp.nstr(maxabs(c1), 3)}")

print("\n== Theorem 1(a): residue at t = infinity of {F, V1} dt for a free invariant F(p, M) ==")
F = (q1[0] * p2[2] - q2[2] * p1[0]) * p1[1] + (q1[1] * p1[2] - q1[2] * p1[1]) ** 2 / p2.dot(p2)
src = br(F, A.V, terms)
Fa = br(F, p1.dot(p1), terms)
q, p = rpoint()
print(f"  D F = {mp.nstr(maxabs(Dflow(F, terms)), 3)}")
a = vdot(p[:3], p[:3])
# on the orbit r1 = sqrt(a) (t - c) sqrt(1 - e^2/(t - c)^2), analytic at t = infinity; residue = coefficient of 1/t
al, tp, tm = roots(A, q, p)
c, e = (tp + tm) / 2, (tp - tm) / 2
f_src = sp.lambdify(XS + [A.R], src, "mpmath")
def g(th, Rad=mp.mpf(50)):
    t = c + Rad * abs(e) * mp.exp(1j * th)
    r1 = mp.sqrt(al) * (t - c) * mp.sqrt(1 - e**2 / (t - c) ** 2)
    return f_src(*[q[i] + t * p[i] for i in range(6)], *p, r1) * (t - c) * 1j
N = 600
res = sum(g(2 * mp.pi * j / N) for j in range(N)) / N / 1j     # (1/2 pi i) oint src dt
Fa_num = sp.lambdify(XS, Fa, "mpmath")(*q, *p)
pred = Z1 / 2 * Fa_num / (mp.sqrt(al) ** 3)
print(f"  (1/2 pi i) oint_|t|=R {{F,V1}} dt = {mp.nstr(res, 15)}")
print(f"  (Z1/2) {{F,a}}/a^(3/2)            = {mp.nstr(pred, 15)}    |diff| = {mp.nstr(abs(res - pred), 3)}")
print(f"  D-invariance of {{F,a}} along the orbit: {mp.nstr(abs(sp.lambdify(XS, Fa, 'mpmath')(*[q[i] + 3 * p[i] for i in range(6)], *p) - Fa_num), 3)}")
