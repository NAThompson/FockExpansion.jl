"""Exact calculus on the S and P° sectors of R^6 = {(q1, q2)}, in the variables (r1, r2, r12).

S:  psi = f(r1, r2, r12).   P°: psi = q1 f + q2 g  (one Cartesian component), stored as the pair (f, g).
Laplacians (Hylleraas form), harmonic polynomials, and exact integration over S^5 of homogeneous sector
functions that are polynomial in r1^(+-1), r2^(+-1), r12^(+-1) (Legendre expansion of r12^(+-1), then rational
integrals in u = tan(alpha/2)).  Everything is exact (sympy rationals and pi).
"""
import functools
import sympy as sp

r1, r2, r12 = R3 = sp.symbols("r1 r2 r12", positive=True)
C12 = (r1**2 + r2**2 - r12**2) / 2  # q1.q2
RHO2 = r1**2 + r2**2


def lapS(f):
    d = sp.diff
    return (d(f, r1, 2) + 2 / r1 * d(f, r1) + d(f, r2, 2) + 2 / r2 * d(f, r2) + 2 * d(f, r12, 2) + 4 / r12 * d(f, r12)
            + (r1**2 - r2**2 + r12**2) / (r1 * r12) * d(f, r1, r12) + (r2**2 - r1**2 + r12**2) / (r2 * r12) * d(f, r2, r12))


def lapP(F):
    f, g = F
    d = sp.diff
    return (lapS(f) + 2 * d(f, r1) / r1 + 2 * d(f, r12) / r12 - 2 * d(g, r12) / r12,
            lapS(g) + 2 * d(g, r2) / r2 + 2 * d(g, r12) / r12 - 2 * d(f, r12) / r12)


def lap(F):
    return lapP(F) if isinstance(F, tuple) else lapS(F)


def mul(a, F):
    return tuple(sp.expand(a * c) for c in F) if isinstance(F, tuple) else sp.expand(a * F)


def add(*Fs):
    if isinstance(Fs[0], tuple):
        return tuple(sp.expand(sum(c)) for c in zip(*Fs))
    return sp.expand(sum(Fs))


def iszero(F):
    return all(sp.simplify(c) == 0 for c in (F if isinstance(F, tuple) else (F,)))


def dot(F, G):
    """Pointwise SO(3)-invariant product, an S function."""
    if isinstance(F, tuple):
        return F[0] * G[0] * r1**2 + (F[0] * G[1] + F[1] * G[0]) * C12 + F[1] * G[1] * r2**2
    return F * G


def even_monos(deg):
    """Monomials in r1^2, r2^2, q1.q2 of homogeneity degree deg (deg even)."""
    k = deg // 2
    return [r1 ** (2 * a) * r2 ** (2 * b) * C12 ** (k - a - b) for a in range(k + 1) for b in range(k + 1 - a)]


def sector_monos(sector, deg):
    """Polynomial sector functions of degree deg."""
    if sector == "S":
        return [sp.expand(m) for m in even_monos(deg)] if deg % 2 == 0 else []
    if deg % 2 == 0:
        return []
    ms = even_monos(deg - 1)
    return [(sp.expand(m), sp.Integer(0)) for m in ms] + [(sp.Integer(0), sp.expand(m)) for m in ms]


def lincomb(cs, basis):
    return add(*[mul(c, b) for c, b in zip(cs, basis)])


def equations(F):
    """Polynomial coefficient equations for F == 0 (F rational in r1, r2, r12)."""
    eqs = []
    for c in (F if isinstance(F, tuple) else (F,)):
        num = sp.numer(sp.together(sp.expand(c)))
        if num != 0:
            eqs += sp.Poly(num, *R3).coeffs()
    return eqs


def solve_lin(build, n, target):
    """Solve lap(build(c)) = target for coefficients c (n of them). Returns (solution dict or None, free symbols)."""
    c = sp.symbols(f"k0:{n}")
    res = add(lap(build(c)), mul(-1, target))
    sol = sp.solve(equations(res), c, dict=True)
    if not sol:
        return None
    s = sol[0]
    zero = {ci: 0 for ci in c}
    return build([sp.sympify(s.get(ci, 0)).subs(zero) for ci in c])  # free parameters set to 0


def harmonics(sector, deg):
    ms = sector_monos(sector, deg)
    c = sp.symbols(f"k0:{len(ms)}")
    eqs = equations(lap(lincomb(c, ms)))
    M = sp.Matrix([[sp.diff(e, ci) for ci in c] for e in eqs]) if eqs else sp.zeros(1, len(ms))
    return [lincomb(list(v), ms) for v in M.nullspace()]


# ---- exact integration over S^5 --------------------------------------------------------------------------
t, u = sp.symbols("t u")


@functools.lru_cache(None)
def Tml(m, l):
    return sp.integrate(t**m * sp.legendre(l, t), (t, -1, 1))


@functools.lru_cache(None)
def Klo(A, B):
    """int_0^{pi/4} cos^A sin^B dphi = int_0^1 u^B (1+u^2)^(-(A+B)/2-1) du  (A+B even)."""
    assert (A + B) % 2 == 0 and B >= 0, (A, B)
    return sp.integrate(sp.cancel(u**B * (1 + u**2) ** (-(A + B) // 2 - 1)), (u, 0, 1))


def K(A, B, part):
    if part == "lo":
        return Klo(A, B)
    if part == "hi":
        return Klo(B, A)
    return Klo(A, B) + Klo(B, A)


def sphere_int(expr):
    """int over S^5 (measure (r1 r2)^2 dphi dt, rho = 1; r1 = cos phi, r2 = sin phi, t = cos theta) of a
    homogeneous S function of even degree. Constant factor of the measure dropped (only ratios are used)."""
    expr = sp.expand(expr)
    tot = sp.Integer(0)
    for term in sp.Add.make_args(expr):
        co, mon = term.as_coeff_Mul()
        pw = mon.as_powers_dict()
        a, b, c = (int(pw.get(s, 0)) for s in R3)
        rest = mon / (r1**a * r2**b * r12**c)
        co = co * rest
        assert co.free_symbols.isdisjoint(R3), term
        e = 0 if c % 2 == 0 else (1 if c > 0 else -1)
        k = (c - e) // 2
        assert k >= 0, term
        poly = sp.Poly(sp.expand((r1**2 + r2**2 - 2 * r1 * r2 * t) ** k), r1, r2, t)
        for (i, j, m), pc in poly.terms():
            A, B = a + i + 2, b + j + 2  # powers of cos, sin including the measure
            if e == 0:
                if m % 2 == 0:
                    tot += co * pc * sp.Rational(2, m + 1) * K(A, B, "all")
                continue
            for l in range(m % 2, m + 1, 2):
                T = Tml(m, l)
                if T == 0:
                    continue
                if e == -1:  # 1/r12 = sum r<^l / r>^(l+1) P_l
                    val = K(A - l - 1, B + l, "lo") + K(A + l, B - l - 1, "hi")
                else:  # r12 = sum [ r<^(l+2)/((2l+3) r>^(l+1)) - r<^l/((2l-1) r>^(l-1)) ] P_l
                    val = (K(A - l - 1, B + l + 2, "lo") + K(A + l + 2, B - l - 1, "hi")) / (2 * l + 3) \
                        - (K(A - l + 1, B + l, "lo") + K(A + l, B - l + 1, "hi")) / (2 * l - 1)
                tot += co * pc * T * val
    return sp.simplify(tot)


def inner(F, G):
    return sphere_int(dot(F, G))


def project(S, basis):
    """Coefficients of the L^2(S^5) projection of the sector function S onto span(basis)."""
    Gm = sp.Matrix([[inner(a, b) for b in basis] for a in basis])
    rhs = sp.Matrix([inner(a, S) for a in basis])
    return [sp.simplify(x) for x in Gm.LUsolve(rhs)]
