"""Follow-up audit (AUDIT_2.md): Theorem 3 step 3 (v) with my own code.
M_Psi = {k1, V12} + {k12, V1} built from the closed forms with core.py's chain rule (nothing imported from the
parent folder); 3x3 matrix of periods (three basis tensors x three planar orbits with the same p):
 (1) 30-digit quadrature at the README's two witnesses (comparison with out_sector_quotient.txt) and at two of mine;
 (2) rigorous ball enclosures (acb.integral) of the determinant at my two points.
Psi(a, b) = Phi(n x a, n x b), n = e_z; basis e_xx, e_xy + e_yx, e_yy of Psi.  Z1 = lam = 1.
Run: ~/.venvs/sao/bin/python a7_step3_det.py > out_a7_step3_det.txt
"""
import cmath
import sympy as sp
import mpmath as mp
from flint import acb, acb_mat, ctx, fmpq
from core import *

mp.mp.dps = 30
ctx.prec = 160
A, B = nuc1(-1), ee(1)
terms = [A, B]
pxx, pxy, pyy = sp.symbols("Psi_xx Psi_xy Psi_yy")
PSI = [pxx, pxy, pyy]
Psi = lambda a, b: pxx * a[0] * b[0] + pxy * (a[0] * b[1] + a[1] * b[0]) + pyy * a[1] * b[1]
wedge = lambda a, b: a[0] * b[1] - a[1] * b[0]
P, qr, v = wedge(p1, p2), q1 - q2, p1 - p2
# k1, k12 divided by i (so that everything is rational with dyadic constants); periods are multiplied by i below
k1 = Psi(p2, p2) * (q1[0] * p1[0] + q1[1] * p1[1]) / (2 * P**2 * wedge(q1, p1) ** 2 * A.R)
k12 = -Psi(p1 + p2, p1 + p2) * (qr[0] * v[0] + qr[1] * v[1]) / (2 * P**2 * wedge(qr, v) ** 2 * B.R)
M = mixed_source(k1, k12, A, B, terms)
comps = [sp.diff(M, x) for x in PSI]
F_mp = lamb(comps, terms)
for c in comps:
    assert all(r.q & (r.q - 1) == 0 for r in c.atoms(sp.Rational)) and not c.atoms(sp.Float)
plain = [sp.lambdify(symargs(terms), c, modules=[{}], cse=True) for c in comps]

Qm = lambda a, b=1: mp.mpf(a) / b
Cm = lambda a, b, c=0, d=1: mp.mpc(Qm(a, b), Qm(c, d))
zero = [mp.mpc(0)] * 6
print("== 1. quadrature, 30 digits ==")
readme_par = [(Cm(1, 2, 1, 3), Qm(-1, 3), Cm(1, 5, 1, 4)), (Cm(-1, 4, 1, 3), Qm(2, 3), Cm(1, 6, 1, 4)), (Cm(2, 5, 1, 3), Qm(1, 7), Cm(-1, 3, 1, 4))]
my_par = [(Cm(3, 7, -1, 5), Qm(-2, 5), Cm(2, 9, 1, 3)), (Cm(-2, 3, 1, 6), Qm(3, 8), Cm(-1, 7, -2, 5)), (Cm(1, 3, 2, 5), Qm(5, 6), Cm(3, 8, -1, 2))]
cases = [("README witness E != 0", [Cm(1, 1), Cm(1, 2), 0, Cm(-2, 3), Cm(3, 4), 0], readme_par, "-26.6695315902 - 213.814804016i"),
         ("README witness E = 0", [Cm(1, 1), 0, 0, Cm(0, 1, 5, 3), Cm(4, 3), 0], readme_par, "11.1253225318 - 55.7087640067i"),
         ("my point E != 0", [Cm(3, 4), Cm(-2, 5), 0, Cm(1, 3), Cm(5, 7), 0], my_par, None),
         ("my point E = 0 (p1 = (3,4), p2 = i(25/13, 60/13))", [Cm(3, 1), Cm(4, 1), 0, Cm(0, 1, 25, 13), Cm(0, 1, 60, 13), 0], my_par, None)]
for name, p, par, ref in cases:
    p = [mp.mpc(x) for x in p]
    rows, mus = [], []
    for x in par:
        q = leaf(zero, p, *x)
        r, mu = period(F_mp, A, B, q, p)
        rows.append([1j * y for y in r]); mus.append(mu)
    d = mp.det(mp.matrix(rows))
    sc = 1
    for r in rows:
        sc *= max(abs(y) for y in r)
    print(f"  [{name}] 2T = {mp.nstr(vdot(p, p), 6)}, ellipse mu = {[mp.nstr(m, 3) for m in mus]}")
    print(f"     det = {mp.nstr(d, 13)}   |det|/prod(row max) = {mp.nstr(abs(d) / sc, 3)}" + (f"   README: {ref}" if ref else ""))

print("\n== 2. ball enclosures at my points ==")
def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), acb(0))

def period_ball(funcs, q, p, tol=2.0**-50):
    a, Bq, r2 = dot(p[:3], p[:3]), dot(q[:3], p[:3]), dot(q[:3], q[:3])
    c = -Bq / a
    e = (Bq * Bq - a * r2).sqrt() / a
    d = [x - y for x, y in zip(q[:3], q[3:])]
    vv = [x - y for x, y in zip(p[:3], p[3:])]
    Av, Bv, d2 = dot(vv, vv), dot(d, vv), dot(d, d)
    disc = (Bv * Bv - Av * d2).sqrt()
    s = [(-Bv + disc) / Av, (-Bv - disc) / Av]
    mu = acb(fmpq(int(min(abs(cmath.acosh(complex((x - c) / e)).real) for x in s) * 500), 1000))
    SA, SB = a.sqrt(), Av.sqrt()
    rt = [(c - x).sqrt() for x in s]
    out = []
    for F in funcs:
        def g(th, analytic, F=F):
            z = mu + acb(0, 1) * th
            ch, sh = z.cosh(), z.sinh()
            t = c + e * ch
            RA = SA * e * sh
            RB = SB * rt[0] * rt[1] * ((t - s[0]) / (c - s[0])).sqrt(analytic=analytic) * ((t - s[1]) / (c - s[1])).sqrt(analytic=analytic)
            return F(*([x + t * y for x, y in zip(q, p)] + list(p) + [RA, SA, RB, SB])) * e * sh * acb(0, 1)
        out.append(acb(0, 1) * acb.integral(g, 0, 2 * acb.pi(), rel_tol=tol, abs_tol=tol, eval_limit=10**6))
    return out

Q = fmpq
bpar = [(acb(Q(3, 7), Q(-1, 5)), acb(Q(-2, 5)), acb(Q(2, 9), Q(1, 3))), (acb(Q(-2, 3), Q(1, 6)), acb(Q(3, 8)), acb(Q(-1, 7), Q(-2, 5))),
        (acb(Q(1, 3), Q(2, 5)), acb(Q(5, 6)), acb(Q(3, 8), Q(-1, 2)))]
bz = [acb(0)] * 6
for name, p in [("my point E != 0", [acb(Q(3, 4)), acb(Q(-2, 5)), acb(0), acb(Q(1, 3)), acb(Q(5, 7)), acb(0)]),
                ("my point E = 0", [acb(3), acb(4), acb(0), acb(0, Q(25, 13)), acb(0, Q(60, 13)), acb(0)])]:
    rows = []
    for al, be, ga in bpar:
        q = [bz[i] + al * p[i] + ga * p[3 + i] for i in range(3)] + [bz[i] + ga * p[i] + be * p[3 + i] for i in range(3)]
        rows.append(period_ball(plain, q, p))
    det = acb_mat(rows).det()
    print(f"  [{name}] det = {det.str(12)};  contains 0: {det.contains(0)}", flush=True)
