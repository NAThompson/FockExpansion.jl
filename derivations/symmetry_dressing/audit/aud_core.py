"""Audit core: an S / P° sector calculus written independently of ../sectors.py.

Differences from the audited code (so that agreement means something):
  * the Hylleraas Laplacians are derived here from the chain rule and tested against the Cartesian Laplacian of R^6;
  * integrals over S^5 use the closed-form integral over mu = cos(theta12),
        int_-1^1 (1 - 2 x mu)^(c/2) dmu = [(r1+r2)^(c+2) - |r1-r2|^(c+2)] / ((c+2) r1 r2),   x = r1 r2 (rho = 1),
    and Fourier integration of cos^A sin^B over [0, pi/4]  (no Legendre expansion, no tan substitution).
S function: sympy expression in r1, r2, r12.  P° function q1 f + q2 g: tuple (f, g).
"""
import functools
import sympy as sp

r1, r2, r12 = sp.symbols("r1 r2 r12", positive=True)
C = (r1**2 + r2**2 - r12**2) / 2
RHO2 = r1**2 + r2**2
D = sp.diff


def lapS(f):
    # grad r1.grad r1 = 1, grad r12.grad r12 = 2, grad r1.grad r12 = (r1^2 - r2^2 + r12^2)/(2 r1 r12); Lap r1 = 2/r1, Lap r12 = 4/r12
    g13 = (r1**2 - r2**2 + r12**2) / (2 * r1 * r12)
    g23 = (r2**2 - r1**2 + r12**2) / (2 * r2 * r12)
    return (D(f, r1, 2) + D(f, r2, 2) + 2 * D(f, r12, 2) + 2 * g13 * D(f, r1, r12) + 2 * g23 * D(f, r2, r12)
            + 2 * D(f, r1) / r1 + 2 * D(f, r2) / r2 + 4 * D(f, r12) / r12)


def lapP(F):
    f, g = F
    # Lap(q1 f) = q1 Lap f + 2 grad_q1 f,  grad_q1 f = f_1 q1/r1 + f_3 (q1 - q2)/r12 ; same for q2 g
    return (lapS(f) + 2 * D(f, r1) / r1 + 2 * D(f, r12) / r12 - 2 * D(g, r12) / r12,
            lapS(g) + 2 * D(g, r2) / r2 + 2 * D(g, r12) / r12 - 2 * D(f, r12) / r12)


def lap(F):
    return lapP(F) if isinstance(F, tuple) else lapS(F)


def smul(a, F):
    return tuple(sp.expand(a * c) for c in F) if isinstance(F, tuple) else sp.expand(a * F)


def sadd(*Fs):
    if isinstance(Fs[0], tuple):
        return tuple(sp.expand(sum(c)) for c in zip(*Fs))
    return sp.expand(sum(Fs))


def zero(F):
    return all(sp.simplify(c) == 0 for c in (F if isinstance(F, tuple) else (F,)))


def pdot(F, G):
    if isinstance(F, tuple):
        return F[0] * G[0] * r1**2 + (F[0] * G[1] + F[1] * G[0]) * C + F[1] * G[1] * r2**2
    return F * G


# ---------------- integration over S^5 ----------------
@functools.lru_cache(None)
def trig(A, B):
    """int_0^{pi/4} cos^A sin^B dphi, A, B >= 0, exact, by Fourier expansion."""
    assert A >= 0 and B >= 0
    # (e + 1/e)^A (e - 1/e)^B = sum d_k e^k
    d = {0: 1}
    for _ in range(A):
        n = {}
        for k, v in d.items():
            n[k + 1] = n.get(k + 1, 0) + v
            n[k - 1] = n.get(k - 1, 0) + v
        d = n
    for _ in range(B):
        n = {}
        for k, v in d.items():
            n[k + 1] = n.get(k + 1, 0) + v
            n[k - 1] = n.get(k - 1, 0) - v
        d = n
    tot = sp.Integer(0)
    if B % 2 == 0:
        sign = (-1) ** (B // 2)
        tot += d.get(0, 0) * sp.pi / 4
        for k, v in d.items():
            if k > 0:
                tot += 2 * v * sp.sin(k * sp.pi / 4) / k
    else:
        sign = (-1) ** ((B - 1) // 2)
        for k, v in d.items():
            if k > 0:
                tot += 2 * v * (1 - sp.cos(k * sp.pi / 4)) / k
    return sp.nsimplify(sign * tot / sp.Integer(2) ** (A + B))


def sphere(expr):
    """int over S^5 (measure r1^2 r2^2 dphi dmu at rho = 1) of an S function, a Laurent polynomial in r1, r2, r12."""
    expr = sp.expand(expr)
    tot = sp.Integer(0)
    for term in sp.Add.make_args(expr):
        co, mon = term.as_coeff_Mul()
        pw = mon.as_powers_dict()
        a, b, c = (int(pw.get(s, 0)) for s in (r1, r2, r12))
        co = co * mon / (r1**a * r2**b * r12**c)
        assert not co.free_symbols & {r1, r2, r12}, term
        assert c >= -1 and a >= -1 and b >= -1, term
        # mu-integral on r1 >= r2
        base = ((r1 + r2) ** (c + 2) - (r1 - r2) ** (c + 2)) / (c + 2)
        half1 = sp.expand(base * r1 ** (a + 1) * r2 ** (b + 1))   # phi in [0, pi/4]: r1 = cos >= r2 = sin
        half2 = sp.expand(base * r1 ** (b + 1) * r2 ** (a + 1))   # phi in [pi/4, pi/2], reflected
        for half in (half1, half2):
            for (i, j), pc in sp.Poly(half, r1, r2).terms():
                tot += co * pc * trig(i, j)
    return sp.simplify(tot)


def inner(F, G):
    return sphere(pdot(F, G))


def project(S, basis):
    Gm = sp.Matrix([[inner(x, y) for y in basis] for x in basis])
    rhs = sp.Matrix([inner(x, S) for x in basis])
    return [sp.simplify(x) for x in Gm.LUsolve(rhs)]


# ---------------- polynomial spaces ----------------
def monos(deg):
    k = deg // 2
    return [sp.expand(r1 ** (2 * i) * r2 ** (2 * j) * C ** (k - i - j)) for i in range(k + 1) for j in range(k + 1 - i)]


def space(sector, deg):
    if sector == "S":
        return monos(deg) if deg % 2 == 0 else []
    if deg % 2 == 0:
        return []
    ms = monos(deg - 1)
    return [(m, sp.Integer(0)) for m in ms] + [(sp.Integer(0), m) for m in ms]


def comb(cs, basis):
    return sadd(*[smul(c, b) for c, b in zip(cs, basis)])


def eqs_of(F):
    out = []
    for c in (F if isinstance(F, tuple) else (F,)):
        num = sp.numer(sp.together(sp.expand(c)))
        if num != 0:
            out += sp.Poly(num, r1, r2, r12).coeffs()
    return out


def harmonic_basis(sector, deg):
    ms = space(sector, deg)
    c = sp.symbols(f"a0:{len(ms)}")
    e = eqs_of(lap(comb(c, ms)))
    if not e:
        return ms
    M = sp.Matrix([[D(x, ci) for ci in c] for x in e])
    return [comb(list(v), ms) for v in M.nullspace()]


def solve_poisson(pref, sector, deg, target):
    """u = pref * (sector polynomial of degree deg) with Lap u = target; None if impossible."""
    ms = space(sector, deg)
    c = sp.symbols(f"a0:{len(ms)}")
    u = smul(pref, comb(c, ms))
    sol = sp.solve(eqs_of(sadd(lap(u), smul(-1, target))), c, dict=True)
    if not sol:
        return None
    s = sol[0]
    return smul(pref, comb([sp.sympify(s.get(ci, 0)).subs({x: 0 for x in c}) for ci in c], ms))


POT = {"Z1": -1 / r1, "Z2": -1 / r2, "lam": 1 / r12}
RAD = {"Z1": r1, "Z2": r2, "lam": r12}


def phi1(h, sector, n):
    out = {}
    for k in POT:
        out[k] = solve_poisson(RAD[k], sector, n, smul(2 * POT[k], h))
        assert out[k] is not None
    return out


def src2(u1, a, b):
    if a == b:
        return smul(2 * POT[a], u1[a])
    return sadd(smul(2 * POT[a], u1[b]), smul(2 * POT[b], u1[a]))


def R2pairs(h, sector, n):
    """dict pair -> element of H_(n+2): residue (coefficient of rho^(n+2) ln rho) per unit couplings."""
    u1 = phi1(h, sector, n)
    basis = harmonic_basis(sector, n + 2)
    keys = list(POT)
    res = {}
    for i, a in enumerate(keys):
        for b in keys[i:]:
            co = project(src2(u1, a, b), basis)
            res[(a, b)] = comb([sp.simplify(x / (2 * n + 8)) for x in co], basis)
    res[("E", "")] = comb([sp.simplify(x / (2 * n + 8)) for x in project(smul(-2 * RHO2, h), basis)], basis)
    return res, u1
