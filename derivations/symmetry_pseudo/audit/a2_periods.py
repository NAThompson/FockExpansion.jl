"""Audit of Theorem 2, steps 2-3: the mixed (Z1*lam) period functional, computed DIRECTLY as
    Pi[f] = oint_c ( {s1_1, V12} + {s1_12, V1} ) dt,   s1_j = {f, W_j} from the logarithmic primitives,
without the identity Pi[f] = {f, I_c} and without the README's closed form of I_c.  Z1 = lam = 1.
Kick 6-vector of an orbit:  K_i = Pi[f = i-th momentum component].
Run: ~/.venvs/sao/bin/python a2_periods.py > out_a2_periods.txt
"""
import sys
import sympy as sp
import mpmath as mp
from core import *

mp.mp.dps = 30
Q = lambda a, b=1: mp.mpf(a) / b
C = lambda a, b, c=0, d=1: mp.mpc(Q(a, b), Q(c, d))
UW = list(sp.symbols("u1 u2 u3 w1 w2 w3"))


def build(A, B, mutate=False):
    terms = [A, B]
    f = sum(UW[i] * PS[i] for i in range(6))
    sA, cA = first_order(f, A, terms)
    sB, cB = first_order(f, B, terms)
    assert cA == 0 and cB == 0
    if mutate:
        sB = -sB
    S = mixed_source(sA, sB, A, B, terms)
    comps = [sp.diff(S, x) for x in UW]
    return lamb(comps, terms), terms


def kicks(func, A, B, q0, p, params, n=None, mumin=0, want=None):
    """kicks of the orbits through leaf(q0, p, params); orbits whose ellipse parameter is < mumin are skipped"""
    rows, mus = [], []
    for al, be, ga in params:
        qq = leaf(q0, p, al, be, ga)
        if ellipse_mu(A, B, qq, p) < mumin:
            continue
        K, mu = period(func, A, B, qq, p, n=n)
        rows.append(K); mus.append(mu)
        if want and len(rows) == want:
            break
    return rows, mus


def report(rows, p, label):
    sv = svals(rows)
    nrm = max(abs(x) for r in rows for x in r)
    kp = max(abs(vdot(r, p)) for r in rows)
    print(f"  [{label}] max|K| = {mp.nstr(nrm, 5)}, max|K.p| = {mp.nstr(kp, 3)}")
    print("     singular values / largest: " + " ".join(mp.nstr(s / sv[0], 3) for s in sv))
    return sv


A, B = nuc1(-1), ee(1)
func, terms = build(A, B)
print("built helium mixed source", file=sys.stderr)

print("== 1. reproduce periods.py section 4 (their K = d_q I_c at their first rng point, numpy default_rng(7)) ==")
import numpy as np
rng = np.random.default_rng(7)
x = rng.normal(size=6); y = rng.normal(size=6); pp = rng.normal(size=6)
q = [mp.mpc(float(a), float(b)) for a, b in zip(x, y)]
p = [mp.mpc(float(a)) for a in pp]
K, mu = period(func, A, B, q, p)
K2, _ = period(func, A, B, q, p, n=800, mufrac=Q(1, 3))
print(f"  my direct period functional (adaptive n, ellipse mu = {mp.nstr(mu, 3)}):")
for k in K:
    print("    ", mp.nstr(k, 15))
print(f"  change with n=800 and another contour (mu/3): {mp.nstr(max(abs(a - b) for a, b in zip(K, K2)), 3)}")
theirs = [11.2922108027892+2.2368468402397j, -5.8224818509058+6.0654954424172j, 4.0932635550379-4.2779286975361j,
          -10.2617999232136-3.6778406350547j, 0.4621789637653-7.3036691053924j, -2.7710412454027+4.3216758298122j]
print(f"  max |mine - out_periods.txt K| = {mp.nstr(max(abs(a - b) for a, b in zip(K, theirs)), 3)}   (their print: 13 digits)")

print("\n== 2. certify.py sample points: my direct kicks, 5x5 determinants ==")
q0 = [C(1, 3), C(-2, 5), C(1, 2, 1, 7), C(3, 4), C(1, 5, -1, 3), C(-1, 2)]
par = [(Q(1, 10), Q(-1, 5), Q(1, 7)), (Q(-1, 3), Q(1, 4), Q(-1, 9)), (Q(1, 6), Q(2, 5), Q(1, 3)),
       (Q(-1, 4), Q(-1, 7), Q(2, 9)), (Q(2, 7), Q(1, 9), Q(-1, 4))]
par = [(a, b, mp.mpc(g, 1) / 3) for a, b, g in par]
cases = {"E != 0": [C(1, 1), C(1, 2), C(-1, 3), C(2, 5), C(-1, 1), C(3, 4)],
         "E = 0": [C(3, 1), C(4, 1), C(0, 1), mp.mpc(1, 2), mp.mpc(2, -1), mp.mpc(0, 5)]}
ref = {"E != 0": (mp.mpc("0.038354788731", "0.007163537186"), mp.mpc("-0.051139718308", "-0.009551382915")),
       "E = 0": (mp.mpc("-6.935181454e-10", "-4.643742404e-10"), mp.mpc("2.7862454e-10", "-4.1611089e-10"))}
for name, p in cases.items():
    rows, mus = kicks(func, A, B, q0, p, par)
    report(rows, p, name + f", 2T = {mp.nstr(vdot(p, p), 5)}, ellipse mu in [{mp.nstr(min(mus), 3)}, {mp.nstr(max(mus), 3)}]")
    for drop, r in zip((5, 0), ref[name]):
        M = mp.matrix([[row[j] for j in range(6) if j != drop] for row in rows])
        d = mp.det(M)
        print(f"     det (coordinate {drop} dropped) = {mp.nstr(d, 12)};  certify.py: {mp.nstr(r, 12)};  rel.diff = {mp.nstr(abs(d - r) / abs(r), 3)}")

print("\n== 3. my own sample points (not used anywhere in the parent folder) ==")
q0m = [C(2, 7, 1, 5), C(-3, 4), C(1, 6, -2, 9), C(5, 8, 1, 3), C(-1, 3, 1, 4), C(4, 9)]
parm = [(Q(1, 5), Q(-1, 4), C(1, 6, 1, 5)), (Q(-2, 7), Q(1, 3), C(-1, 8, 1, 4)), (Q(1, 9), Q(3, 7), C(1, 4, -1, 6)),
        (Q(-1, 5), Q(-1, 6), C(2, 7, 1, 3)), (Q(3, 8), Q(1, 7), C(-1, 5, -1, 4)), (Q(-1, 7), Q(2, 9), C(1, 3, 2, 7)),
        (Q(2, 5), Q(-3, 8), C(-2, 9, 1, 6)), (Q(1, 3), Q(1, 2), C(3, 5, 1, 2)), (Q(-3, 5), Q(2, 3), C(-1, 2, 2, 5)),
        (Q(4, 7), Q(-5, 9), C(2, 3, -3, 7)), (Q(-5, 6), Q(-2, 5), C(-3, 4, -1, 2)), (Q(7, 9), Q(4, 5), C(1, 2, 3, 4)),
        (Q(-1, 2), Q(6, 7), C(5, 6, -2, 3)), (Q(5, 4), Q(-1, 1), C(-4, 5, 3, 5)), (Q(-6, 5), Q(3, 4), C(3, 7, -5, 6))]
MUMIN = Q(6, 100)
mycases = {
    "E != 0, real rational p": [C(2, 3), C(-1, 5), C(3, 7), C(1, 4), C(5, 6), C(-2, 9)],
    "E != 0, complex p": [C(2, 3, 1, 4), C(-1, 5, 2, 3), C(3, 7), C(1, 4, -1, 2), C(5, 6), C(-2, 9, 1, 7)],
    "E = 0, null p": [C(1, 1), C(2, 1), C(2, 1), mp.mpc(1, 2), mp.mpc(2, -1), mp.mpc(0, 3)],
}
store = {}
for name, p in mycases.items():
    rows, mus = kicks(func, A, B, q0m, p, parm, mumin=MUMIN, want=7)
    sv = report(rows, p, f"{len(rows)} orbits; " + name + f", 2T = {mp.nstr(vdot(p, p), 5)}, mu in [{mp.nstr(min(mus), 3)}, {mp.nstr(max(mus), 3)}]")
    store[name] = (p, rows)
    # scaling argument for E: (q, p) -> (q, mu p) multiplies the kick by mu^-3
    if name.startswith("E != 0, real"):
        s = mp.mpc(Q(3, 2), Q(1, 2))
        ps = [s * x for x in p]
        qq = leaf(q0m, p, *parm[0])
        K1, _ = period(func, A, B, qq, p)
        K2, _ = period(func, A, B, qq, ps)
        print(f"     scaling p -> mu p (mu = 1.5+0.5i): max|K(mu p) - mu^-3 K(p)| = {mp.nstr(max(abs(a - b / s**3) for a, b in zip(K2, K1)), 3)}")

print("\n== 4. step 2: Pi[f] = u.K_1 + w.K_2 for f with non-trivial Hessian and L-dependence (direct source from logs) ==")
Lx, Ly, Lz = sp.symbols("Lx Ly Lz")
Ls = sp.Matrix([Lx, Ly, Lz])
subL = dict(zip(Ls, Lvec))
fs = {
    "(p1.p2) p1x + Lz p2y": p1.dot(p2) * p1[0] + Lz * p2[1],
    "(p1 x L)_x + Ly^2/(p2.p2)": p1.cross(Ls)[0] + Ly**2 / p2.dot(p2),
    "(p1 x p2)_z/|p1 x p2|": p1.cross(p2)[2] / sp.sqrt(p1.cross(p2).dot(p1.cross(p2))),
    "T = (p1^2+p2^2)/2": (p1.dot(p1) + p2.dot(p2)) / 2,
    "Lx^2 Ly + |L|": Lx**2 * Ly + sp.sqrt(Ls.dot(Ls)),
}
p = mycases["E != 0, complex p"]
qq = next(leaf(q0m, p, *x) for x in parm if ellipse_mu(A, B, leaf(q0m, p, *x), p) >= MUMIN)
Kq, _ = period(func, A, B, qq, p)
for name, fL in fs.items():
    f = fL.subs(subL)
    sA, cA = first_order(f, A, terms)
    sB, cB = first_order(f, B, terms)
    S = mixed_source(sA, sB, A, B, terms)
    Pi, _ = period(lamb([S], terms), A, B, qq, p)
    uw = [sp.diff(fL, x).subs(subL) for x in PS]
    uwn = sp.lambdify(XS, uw, "mpmath")(*qq, *p)
    pred = vdot(uwn, Kq)
    print(f"  f = {name:28s} Pi = {mp.nstr(Pi[0], 12)},  |Pi - (u,w).K| = {mp.nstr(abs(Pi[0] - pred), 3)}")

print("\n== 5. controls ==")
p = mycases["E != 0, complex p"]
print("  (a) two nuclei instead of the repulsion (lam -> Z2), f with mixed Hessian d^2f/dp1 dp2 != 0: source is non-zero, period must vanish")
A2, B2 = nuc1(-1), nuc2(-1)
t2 = [A2, B2]
for name in ["(p1.p2) p1x + Lz p2y", "(p1 x p2)_z/|p1 x p2|"]:
    f = fs[name].subs(subL)
    sA, _ = first_order(f, A2, t2)
    sB, _ = first_order(f, B2, t2)
    S = mixed_source(sA, sB, A2, B2, t2)
    F = lamb([S], t2)
    Pi, mu = period(F, A2, B2, qq, p)
    nodes, (SA, SB), _ = contour(A2, B2, qq, p, 8)
    t, w, RA, RB = nodes[3]
    val = F(*[qq[i] + t * p[i] for i in range(6)], *p, RA, SA, RB, SB)[0]
    print(f"      f = {name:24s} |source at a contour point| = {mp.nstr(abs(val), 5)},  |period| = {mp.nstr(abs(Pi[0]), 3)}   (ellipse mu = {mp.nstr(mu, 3)})")
print("  (b) relative Coulomb + centre-of-mass Coulomb (separable, both terms depend on q1 and q2): kicks must vanish")
A3, B3 = cm(-1), ee(1)
t3 = [A3, B3]
for name in ["(p1.p2) p1x + Lz p2y", "(p1 x p2)_z/|p1 x p2|"]:
    f = fs[name].subs(subL)
    sA, _ = first_order(f, A3, t3)
    sB, _ = first_order(f, B3, t3)
    S = mixed_source(sA, sB, A3, B3, t3)
    F = lamb([S], t3)
    Pi, mu = period(F, A3, B3, qq, p)
    nodes, (SA, SB), _ = contour(A3, B3, qq, p, 8)
    t, w, RA, RB = nodes[3]
    val = F(*[qq[i] + t * p[i] for i in range(6)], *p, RA, SA, RB, SB)[0]
    print(f"      f = {name:24s} |source at a contour point| = {mp.nstr(abs(val), 5)},  |period| = {mp.nstr(abs(Pi[0]), 3)}   (ellipse mu = {mp.nstr(mu, 3)})")
print("  (c) deliberately wrong first-order solution (s1_12 -> -s1_12): K.p = 0 and rank 5 must FAIL")
fm, _ = build(A, B, mutate=True)
rows, mus = kicks(fm, A, B, q0m, p, parm, mumin=MUMIN, want=7)
report(rows, p, "mutated")
print("  (d) helium at the same point and orbits, for comparison")
report(store["E != 0, complex p"][1], p, "helium")
