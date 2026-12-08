"""Rigorous (ball arithmetic, python-flint acb.integral) enclosure of the DIRECT mixed-period functional
    K_i = oint_c ( {s1_1, V12} + {s1_12, V1} ) dt   for f = i-th momentum component,
s1_j = {f, W_j} differentiated from the logarithmic primitives (core.py; nothing imported from the parent folder).
This certifies the rank statement of Theorem 2 step 3 for the period functional itself, independently of the identity
period = {f, I_c}, of the README's closed form of I_c and of periods.py.  Points: those of certify.py A (so that the
two certificates can be compared) and one point of my own.
Run: ~/.venvs/sao/bin/python a6_ball.py > out_a6_ball.txt
"""
import sys, cmath, time
import sympy as sp
from flint import acb, acb_mat, ctx, fmpq
from core import *

ctx.prec = 160
UW = list(sp.symbols("u1 u2 u3 w1 w2 w3"))
A, B = nuc1(-1), ee(1)
terms = [A, B]
f = sum(UW[i] * PS[i] for i in range(6))
sA, cA = first_order(f, A, terms)
sB, cB = first_order(f, B, terms)
S = mixed_source(sA, sB, A, B, terms)
comps = [sp.diff(S, x) for x in UW]
for c in comps:   # plain-python evaluation is exact only if every rational constant is dyadic
    for r in c.atoms(sp.Rational):
        assert r.q & (r.q - 1) == 0, r
    assert not c.atoms(sp.Float)
plain = [sp.lambdify(symargs(terms), c, modules=[{}], cse=True) for c in comps]


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), acb(0))


def period_ball(q, p, tol=2.0**-50):
    q1_, q2_, p1_, p2_ = q[:3], q[3:], p[:3], p[3:]
    a, Bq, r2 = dot(p1_, p1_), dot(q1_, p1_), dot(q1_, q1_)
    c = -Bq / a
    e = (Bq * Bq - a * r2).sqrt() / a
    d = [x - y for x, y in zip(q1_, q2_)]
    v = [x - y for x, y in zip(p1_, p2_)]
    Av, Bv, d2 = dot(v, v), dot(d, v), dot(d, d)
    disc = (Bv * Bv - Av * d2).sqrt()
    s = [(-Bv + disc) / Av, (-Bv - disc) / Av]
    mus = [abs(cmath.acosh(complex((x - c) / e)).real) for x in s]
    mu = acb(fmpq(int(min(mus) * 500), 1000))       # any mu > 0 inside is rigorous: closed contour, analytic integrand
    SA, SB = a.sqrt(), Av.sqrt()
    rt = [(c - x).sqrt() for x in s]
    out = []
    for F in plain:
        def g(th, analytic, F=F):
            z = mu + acb(0, 1) * th
            ch, sh = z.cosh(), z.sinh()
            t = c + e * ch
            RA = SA * e * sh
            # the ellipse is convex and contains c but not s_k, so (t - s_k)/(c - s_k) avoids the negative real axis
            RB = SB * rt[0] * rt[1] * ((t - s[0]) / (c - s[0])).sqrt(analytic=analytic) * ((t - s[1]) / (c - s[1])).sqrt(analytic=analytic)
            args = [x + t * y for x, y in zip(q, p)] + list(p) + [RA, SA, RB, SB]
            return F(*args) * e * sh * acb(0, 1)
        out.append(acb.integral(g, 0, 2 * acb.pi(), rel_tol=tol, abs_tol=tol, eval_limit=10**6))
    return out


def leafb(q0, p, al, be, ga):
    return [q0[i] + al * p[i] + ga * p[3 + i] for i in range(3)] + [q0[3 + i] + ga * p[i] + be * p[3 + i] for i in range(3)]


Q = fmpq
show = lambda x: x.str(10)
q0c = [acb(Q(1, 3)), acb(Q(-2, 5)), acb(Q(1, 2), Q(1, 7)), acb(Q(3, 4)), acb(Q(1, 5), Q(-1, 3)), acb(Q(-1, 2))]
parc = [(Q(1, 10), Q(-1, 5), Q(1, 7)), (Q(-1, 3), Q(1, 4), Q(-1, 9)), (Q(1, 6), Q(2, 5), Q(1, 3)),
        (Q(-1, 4), Q(-1, 7), Q(2, 9)), (Q(2, 7), Q(1, 9), Q(-1, 4))]
parc = [(acb(a), acb(b), acb(g, 1) / 3) for a, b, g in parc]
q0m = [acb(Q(2, 7), Q(1, 5)), acb(Q(-3, 4)), acb(Q(1, 6), Q(-2, 9)), acb(Q(5, 8), Q(1, 3)), acb(Q(-1, 3), Q(1, 4)), acb(Q(4, 9))]
parm = [(Q(1, 5), Q(-1, 4), (Q(1, 6), Q(1, 5))), (Q(-2, 7), Q(1, 3), (Q(-1, 8), Q(1, 4))), (Q(1, 9), Q(3, 7), (Q(1, 4), Q(-1, 6))),
        (Q(-1, 5), Q(-1, 6), (Q(2, 7), Q(1, 3))), (Q(3, 8), Q(1, 7), (Q(-1, 5), Q(-1, 4)))]
parm = [(acb(a), acb(b), acb(*g)) for a, b, g in parm]
cases = [
    ("certify.py point, E != 0", [acb(Q(1)), acb(Q(1, 2)), acb(Q(-1, 3)), acb(Q(2, 5)), acb(Q(-1)), acb(Q(3, 4))], q0c, parc),
    ("certify.py point, E = 0 (null p)", [acb(3), acb(4), acb(0), acb(1, 2), acb(2, -1), acb(0, 5)], q0c, parc),
    ("my point, E != 0", [acb(Q(2, 3)), acb(Q(-1, 5)), acb(Q(3, 7)), acb(Q(1, 4)), acb(Q(5, 6)), acb(Q(-2, 9))], q0m, parm),
    ("my point, E = 0 (null p)", [acb(1), acb(2), acb(2), acb(1, 2), acb(2, -1), acb(0, 3)], q0m, parm),
]
only = sys.argv[1:] and int(sys.argv[1])
for idx, (name, p, q0, par) in enumerate(cases):
    if only is not False and only != [] and idx != only:
        continue
    t0 = time.time()
    print(f"[{name}]  2T = {show(dot(p, p))}", flush=True)
    rows = []
    for al, be, ga in par:
        K = period_ball(leafb(q0, p, al, be, ga), p)
        rows.append(K)
        print(f"    K.p = {show(dot(K, p))}   (max radius of K: {max(float(x.rad()) for x in K):.1e})", flush=True)
    for drop in (5, 0):
        M = acb_mat([[r[j] for j in range(6) if j != drop] for r in rows])
        det = M.det()
        print(f"    det (coordinate {drop} dropped) = {show(det)};  contains 0: {det.contains(0)}", flush=True)
    print(f"    ({time.time() - t0:.0f} s)", flush=True)
