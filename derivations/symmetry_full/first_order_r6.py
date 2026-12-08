"""First-order symmetries of the full two-electron operator on R^6, all couplings (exact, symbolic).

    H = -1/2 Delta_6 + V - E,   V = -Z1/r1 - Z2/r2 + lam/r12,   x = (q1, q2) in R^6,
    r1 = |q1|, r2 = |q2|, r12 = |q1 - q2|.

S = xi(x).grad + c(x) is a symmetry if H S = R H for some operator R.  Steps (each one checked below):

 (1) Determining equations, from the coefficients of H S - R H with generic functions xi_i, c, mu and
     R = S + mu (R - S must be a function because H S - S H has order <= 2):
        order 2:  d_i xi_j + d_j xi_i = mu delta_ij          (xi conformal Killing, mu = div(xi)/3)
        order 1:  grad c = -1/2 Delta xi   (= grad mu for a conformal Killing field in d = 6)
        order 0:  -1/2 Delta c - xi.grad V = mu (V - E).
 (2) Conformal Killing fields of flat R^6 (28 parameters; that there are no others is classical, and
     is re-derived by exact rank in ckt_degree_bound_r6.py):
        xi = a + W x + s x + 2 (b.x) x - b |x|^2,  W antisymmetric,  mu = 2 s + 4 b.x,  c = mu + c0.
     Delta c = 0, so the order-0 equation is the scalar identity
        F := xi.grad V + mu (V - E) = 0.
 (3) F = -mu E + sum_i k_i P_i / rho_i^3,  rho_i in (r1, r2, r12),  k_i in (-Z1, -Z2, lam),
        P_i = mu rho_i^2 - 1/2 xi.grad(rho_i^2)     (polynomials in x).
     rho_1^2, rho_2^2, rho_12^2 are three distinct irreducible polynomials (quadratic forms of rank 3),
     so they are multiplicatively independent modulo squares in C(x) and C(x)(r1, r2, r12) has degree 8
     over C(x) with basis the products of distinct rho's (Kummer).  F = -mu E + sum_i (k_i P_i/rho_i^4) rho_i
     is an expansion in the basis elements 1, r1, r2, r12, hence
        F = 0   <=>   mu E = 0  and  P_i = 0 for every i with k_i != 0     (polynomial identities).
     The conditions depend only on WHICH couplings vanish, never on their values.
 (4) The polynomial identities are linear in the 28 parameters; they are solved exactly for each pattern.
  (5) Independent of (3): for helium and for a generic rational coupling the identity F = 0 is evaluated
     at exact rational points of R^6 at which r1, r2, r12 are rational (no square roots anywhere); the
     rank of the resulting linear system over Q bounds the solution space from above and reproduces the
     same dimension.  Every basis operator is finally checked directly: the operator H S - (S + mu) H has
     order <= 2, and it annihilates 1, x_i, x_i x_j (radicals handled exactly), hence is zero.

usage: python first_order_r6.py   -> out_first_order_r6.txt
"""
import itertools
import random
from fractions import Fraction
from math import isqrt
import sympy as sp

x = sp.symbols("x1:7", real=True)
q1, q2 = sp.Matrix(x[:3]), sp.Matrix(x[3:])
Z1, Z2, lam, E = sp.symbols("Z1 Z2 lam E")
rho2 = {"Z1": q1.dot(q1), "Z2": q2.dot(q2), "lam": (q1 - q2).dot(q1 - q2)}
sign = {"Z1": -1, "Z2": -1, "lam": 1}
csym = {"Z1": Z1, "Z2": Z2, "lam": lam}


def lap(f):
    return sum(sp.diff(f, v, 2) for v in x)


# ---------------------------------------------------------------- (1) determining equations
def determining_equations():
    f = sp.Function("f")(*x)
    Vg = sp.Function("V")(*x)
    xi = [sp.Function(f"xi{i+1}")(*x) for i in range(6)]
    c = sp.Function("c")(*x)
    mu = sp.Function("mu")(*x)
    H = lambda g: -lap(g) / 2 + (Vg - E) * g
    S = lambda g: sum(xi[i] * sp.diff(g, x[i]) for i in range(6)) + c * g
    expr = sp.expand(H(S(f)) - S(H(f)) - mu * H(f))
    # coefficients of the derivatives of f
    ok = True
    for i in range(6):
        for j in range(i, 6):
            d2 = sp.diff(f, x[i], x[j])
            got = expr.coeff(d2)
            want = -(sp.diff(xi[i], x[j]) + sp.diff(xi[j], x[i])) / (1 if i != j else 2) + (mu / 2 if i == j else 0)
            ok &= sp.simplify(got - want) == 0
            expr = sp.expand(expr - got * d2)
    for i in range(6):
        d1 = sp.diff(f, x[i])
        got = expr.coeff(d1)
        want = -lap(xi[i]) / 2 - sp.diff(c, x[i])
        ok &= sp.simplify(got - want) == 0
        expr = sp.expand(expr - got * d1)
    got = expr.coeff(f)
    want = -lap(c) / 2 - sum(xi[i] * sp.diff(Vg, x[i]) for i in range(6)) - mu * (Vg - E)
    ok &= sp.simplify(got - want) == 0
    ok &= sp.expand(expr - got * f) == 0
    return ok


# ---------------------------------------------------------------- (2) conformal Killing fields
a = sp.symbols("a1:7")
b = sp.symbols("b1:7")
s, c0 = sp.symbols("s c0")
wpairs = list(itertools.combinations(range(6), 2))
w = {ij: sp.Symbol(f"w{ij[0]+1}{ij[1]+1}") for ij in wpairs}
W = sp.zeros(6, 6)
for (i, j), sym in w.items():
    W[i, j], W[j, i] = sym, -sym
X = sp.Matrix(x)
bv, av = sp.Matrix(b), sp.Matrix(a)
XI = av + W * X + s * X + 2 * bv.dot(X) * X - bv * X.dot(X)
MU = 2 * s + 4 * bv.dot(X)
C = MU + c0
PARAMS = list(a) + list(w.values()) + [s] + list(b)  # 28
ALL = PARAMS + [c0]


def check_ckv():
    ok = True
    for i in range(6):
        for j in range(6):
            ok &= sp.expand(sp.diff(XI[i], x[j]) + sp.diff(XI[j], x[i]) - (MU if i == j else 0)) == 0
        ok &= sp.expand(sp.diff(C, x[i]) + lap(XI[i]) / 2) == 0
    ok &= sp.expand(lap(C)) == 0
    return ok


# ---------------------------------------------------------------- (3), (4) polynomial identities
def P_of(key):
    r2 = rho2[key]
    return sp.expand(MU * r2 - sum(XI[i] * sp.diff(r2, x[i]) for i in range(6)) / 2)


RS = {"Z1": sp.Symbol("R1"), "Z2": sp.Symbol("R2"), "lam": sp.Symbol("R12")}  # R_i stands for rho_i


def Dx(expr, j):
    """d/dx_j of an expression in x and the symbols R_i = rho_i (chain rule: dR/dx = d(rho^2)/dx / (2R))."""
    return sp.diff(expr, x[j]) + sum(sp.diff(expr, RS[k]) * sp.diff(rho2[k], x[j]) / (2 * RS[k]) for k in rho2)


def is_zero_mod_radicals(expr, extra=()):
    """expr (rational in x, R_i, polynomial in `extra`) vanishes modulo R_i^2 = rho_i^2."""
    num = sp.numer(sp.together(expr))
    P = sp.Poly(sp.expand(num), *RS.values())
    red = 0
    for mon, co in P.terms():
        t = co
        for e, k in zip(mon, RS):
            t = t * rho2[k] ** (e // 2) * RS[k] ** (e % 2)
        red += t
    return sp.expand(red) == 0


def check_F_decomposition():
    """F = -mu E + sum k_i P_i / rho_i^3, verified symbolically (R_i^2 = rho_i^2 used exactly)."""
    V = sum(sign[k] * csym[k] / RS[k] for k in rho2)
    F = sum(XI[i] * Dx(V, i) for i in range(6)) + MU * (V - E)
    G = -MU * E + sum(sign[k] * csym[k] * P_of(k) / RS[k] ** 3 for k in rho2)
    return is_zero_mod_radicals(F - G)


def check_irreducible():
    """the three rho^2 are irreducible over Q(i) (rank-3 quadratic forms: irreducible over C) and distinct."""
    ok = True
    for k, r2 in rho2.items():
        fl = sp.factor_list(r2, *x, extension=sp.I)
        ok &= len(fl[1]) == 1 and fl[1][0][1] == 1
        hess = sp.hessian(r2, x)
        ok &= hess.rank() == 3
    ok &= len({sp.expand(v) for v in rho2.values()}) == 3
    return ok


def solve_pattern(active, E_nonzero):
    eqs = []
    if E_nonzero:
        eqs += sp.Poly(MU, *x).coeffs()
    for k in active:
        eqs += sp.Poly(P_of(k), *x).coeffs()
    eqs = [e for e in eqs if e != 0]
    if not eqs:
        return {}, 28
    A, _ = sp.linear_eq_to_matrix(eqs, PARAMS)
    rank = A.rank()
    sol = sp.solve(eqs, PARAMS, dict=True)[0] if eqs else {}
    return sol, 28 - rank


def describe(sol):
    """explicit basis: one operator per free parameter."""
    free = [p for p in ALL if p not in sol]
    ops = []
    for p in free:
        sub = {q: (1 if q == p else 0) for q in free}
        xi = [sp.expand(XI[i].subs(sol).subs(sub)) for i in range(6)]
        c = sp.expand(C.subs(sol).subs(sub))
        mu = sp.expand(MU.subs(sol).subs(sub))
        ops.append((p, xi, c, mu))
    return ops


d = sp.symbols("d1:7")  # d_i stands for d/dx_i


def opstr(xi, c):
    e = sum(xi[i] * d[i] for i in range(6)) + c
    return str(sp.collect(sp.expand(e), d))


def direct_check(xi, c, mu, vals):
    """T = H S - (S + mu) H is a differential operator of order <= 2 (H S - S H and mu H are), so T = 0 iff
    T f = 0 for the 28 polynomials f of degree <= 2 (1, x_i, x_i x_j).  The radicals are the symbols R_i with
    the exact chain rule, and R_i^2 = rho_i^2 is used exactly."""
    V = sum(sign[k] * vals.get(k, 0) / RS[k] for k in rho2)
    Ev = vals.get("E", 0)
    lapR = lambda g: sum(Dx(Dx(g, j), j) for j in range(6))
    H = lambda g: -lapR(g) / 2 + (V - Ev) * g
    S = lambda g: sum(xi[i] * Dx(g, i) for i in range(6)) + c * g
    tests = [sp.Integer(1)] + list(x) + [x[i] * x[j] for i in range(6) for j in range(i, 6)]
    return all(is_zero_mod_radicals(H(S(f)) - S(H(f)) - mu * H(f)) for f in tests)


# ---------------------------------------------------------------- (5) exact evaluation at rational points
def rational_points(npts, seed=1, R=40):
    """points (q1, q2) in Q^6 with r1, r2, r12 rational, no zero or repeated |component| in q1, q2, q1-q2,
    scalene triangle."""
    vecs = []
    for v in itertools.product(range(-R, R + 1), repeat=3):
        n2 = v[0] ** 2 + v[1] ** 2 + v[2] ** 2
        r = isqrt(n2)
        if r * r == n2 and 0 not in v and len({abs(t) for t in v}) == 3 and r <= R:
            vecs.append((v, r))
    rng = random.Random(seed)
    pts = []
    byr = vecs[:]
    rng.shuffle(byr)
    seen = set()
    for (u, ru) in byr:
        for (v, rv) in byr[:400]:
            dd = tuple(ui - vi for ui, vi in zip(u, v))
            n2 = sum(t * t for t in dd)
            r = isqrt(n2)
            if r * r != n2 or r == 0 or 0 in dd or len({abs(t) for t in dd}) < 3 or len({ru, rv, r}) < 3:
                continue
            cr = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
            if cr == (0, 0, 0) or (u, v) in seen:
                continue
            seen.add((u, v))
            den = rng.choice([3, 5, 7, 11, 13])
            pts.append(([Fraction(t, den) for t in u + v], Fraction(ru, den), Fraction(rv, den), Fraction(r, den)))
            break
        if len(pts) >= npts:
            break
    return pts


def _poly_eval(expr, pt):
    """exact value (Fraction) of a polynomial with rational coefficients at a rational point."""
    tot = Fraction(0)
    for mon, co in sp.Poly(expr, *x).terms():
        t = Fraction(int(co.p), int(co.q))
        for e, v in zip(mon, pt):
            t *= v ** e
        tot += t
    return tot


def point_rank(vals, npts=60):
    """rank over Q of the linear system {F(x_k) = 0} in the 28 parameters; F = sum_p p F_p(x),
    F_p = -E mu_p + sum_i k_i P_{i,p}(x) / rho_i^3, evaluated in exact rational arithmetic."""
    from flint import fmpq_mat, fmpq
    Ev = sp.Rational(vals.get("E", 0))
    mu_p = [sp.expand(MU).coeff(p) for p in PARAMS]
    P_p = {k: [sp.expand(P_of(k)).coeff(p) for p in PARAMS] for k in rho2}
    assert sp.expand(MU - sum(p * m for p, m in zip(PARAMS, mu_p))) == 0
    for k in rho2:
        assert sp.expand(P_of(k) - sum(p * m for p, m in zip(PARAMS, P_p[k]))) == 0
    rows = []
    for pt, r1, r2, r12 in rational_points(npts):
        assert sum(t * t for t in pt[:3]) == r1 * r1 and sum(t * t for t in pt[3:]) == r2 * r2
        assert sum((u - v) ** 2 for u, v in zip(pt[:3], pt[3:])) == r12 * r12
        rho = {"Z1": r1, "Z2": r2, "lam": r12}
        row = []
        for j in range(len(PARAMS)):
            v = -Fraction(int(Ev.p), int(Ev.q)) * _poly_eval(mu_p[j], pt)
            for k in rho2:
                kv = sp.Rational(vals.get(k, 0))
                if kv != 0:
                    v += sign[k] * Fraction(int(kv.p), int(kv.q)) * _poly_eval(P_p[k][j], pt) / rho[k] ** 3
            row.append(fmpq(v.numerator, v.denominator))
        rows.append(row)
    return fmpq_mat(rows).rank(), len(rows)


if __name__ == "__main__":
    import os
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "out_first_order_r6.txt"), "w")

    def log(*args):
        print(*args)
        print(*args, file=out)
        out.flush()

    log("First-order symmetries S = xi.grad + c of H = -1/2 Delta_6 - Z1/r1 - Z2/r2 + lam/r12 - E on R^6")
    log("notation: (x1,x2,x3) = q1, (x4,x5,x6) = q2, d_i = d/dx_i;  H S = (S + mu) H")
    log()
    log(f"(1) determining equations (generic xi, c, mu, V; coefficients of H S - (S+mu) H):  "
        f"{'verified' if determining_equations() else 'FAILED'}")
    log("      order 2: d_i xi_j + d_j xi_i = mu delta_ij;  order 1: grad c = -1/2 Delta xi;"
        "  order 0: -1/2 Delta c - xi.grad V = mu (V - E)")
    log(f"(2) 28-parameter conformal Killing field, mu = 2s + 4 b.x, c = mu + c0, Delta c = 0:  "
        f"{'verified' if check_ckv() else 'FAILED'}")
    log(f"(3) F = xi.grad V + mu(V-E) = -mu E + sum_i k_i P_i/rho_i^3,  P_i = mu rho_i^2 - xi.grad(rho_i^2)/2:  "
        f"{'verified' if check_F_decomposition() else 'FAILED'}")
    log(f"    r1^2, r2^2, r12^2 irreducible over Q(i), Hessian rank 3, pairwise distinct:  "
        f"{'verified' if check_irreducible() else 'FAILED'}")
    log("    => F = 0  <=>  mu E = 0 and P_i = 0 for each nonzero coupling (Kummer: 1, r1, r2, r12 are independent"
        " over C(x))")
    log()
    patterns = [
        ("kinetic only, E = 0", [], False),
        ("kinetic only, E != 0", [], True),
        ("Z1 only, E = 0", ["Z1"], False),
        ("Z1 only, E != 0", ["Z1"], True),
        ("Z1, Z2 (lam = 0), E = 0", ["Z1", "Z2"], False),
        ("Z1, Z2 (lam = 0), E != 0", ["Z1", "Z2"], True),
        ("lam only, E = 0", ["lam"], False),
        ("lam only, E != 0", ["lam"], True),
        ("Z1, lam (Z2 = 0), E = 0", ["Z1", "lam"], False),
        ("Z1, lam (Z2 = 0), E != 0", ["Z1", "lam"], True),
        ("Z1, Z2, lam, E = 0", ["Z1", "Z2", "lam"], False),
        ("Z1, Z2, lam, E != 0", ["Z1", "Z2", "lam"], True),
    ]
    test_vals = {"Z1": sp.Rational(17, 10), "Z2": sp.Rational(9, 10), "lam": sp.Rational(61, 100),
                 "E": sp.Rational(-137, 100)}
    summary = []
    for tag, active, Enz in patterns:
        sol, dim = solve_pattern(active, Enz)
        ops = describe(sol)
        assert len(ops) == dim + 1
        vals = {k: test_vals[k] for k in active}
        if Enz:
            vals["E"] = test_vals["E"]
        good = all(direct_check(xi, c, mu, vals) for _, xi, c, mu in ops)
        prank, npts = point_rank(vals)
        log(f"== {tag}: {dim} conformal Killing fields + constants = {dim + 1} first-order symmetries")
        log(f"   direct check (H S - (S+mu) H) f = 0, f = 1, x_i, x_i x_j, for each basis operator, couplings {vals}: "
            f"{'all pass' if good else 'FAILED'}")
        log(f"   exact evaluation of F at {npts} rational points with rational r1, r2, r12: rank {prank} "
            f"=> at most {28 - prank} fields  ({'agrees' if 28 - prank == dim else 'DISAGREES'})")
        for p, xi, c, mu in ops:
            log(f"     [{p}]  S = {opstr(xi, c)}" + (f"      (mu = {mu})" if mu != 0 else ""))
        summary.append((tag, dim + 1))
        log()
    # helium values as an extra point check
    he = {"Z1": 2, "Z2": 2, "lam": 1, "E": sp.Rational("-2.903724377034120")}
    prank, npts = point_rank(he)
    log(f"helium (Z1 = Z2 = 2, lam = 1, E = -2.903724377034120): point rank {prank} of 28 at {npts} points "
        f"=> at most {28 - prank} fields + constants = {29 - prank}")
    he0 = {"Z1": 2, "Z2": 2, "lam": 1}
    prank, npts = point_rank(he0)
    log(f"helium at E = 0: point rank {prank} of 28 at {npts} points => at most {29 - prank} symmetries")
    log()
    log("summary (number of first-order symmetries, constants included):")
    for tag, n in summary:
        log(f"   {tag:32s} {n}")
