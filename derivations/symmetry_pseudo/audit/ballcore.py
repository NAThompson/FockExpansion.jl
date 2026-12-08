"""Ball-arithmetic engine for the direct mixed-period functional (same code as in a6_ball.py)."""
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


