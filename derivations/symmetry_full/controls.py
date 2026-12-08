"""Controls for intertwiners.py: known vector operators of the integrable limits as sector intertwiners S -> P.

For each R^6 operator O (real forms, factors of i dropped) and target sector B:
 (1) O(e^{a x + b y + c z}) = e^{...} sum_k T_k d_k(x, y, z; a, b, c) is verified as an identity in the six Cartesian
     coordinates; d_k is the full symbol of the sector operator D = sum d_{k,abc} dx^a dy^b dz^c  (S -> B).
 (2) H_B(D f) = D(H_S f) for a generic function f(x, y, z) and symbolic couplings (those of the limit): symbolic.
 (3) reduced form D_red = D - A' Ht_S (A' = the d_x^2 coefficients, Ht_S = -H_S/(2x)); then
     H_B D_red = (D + H_B A'/(2x)) H_S, so D_red is a reduced intertwiner (symbolic, from (2)).
 (4) the Taylor coefficients of D_red at the base point satisfy every equation of intertwiners.System exactly mod p,
     the known operators are linearly independent, and their number is <= the plateau of J.
"""
import sys
import itertools
from fractions import Fraction
import sympy as sp
import sector_operators as so
import intertwiners as it

X, Y, Z = so.X, so.Y, so.Z
q1, q2 = so.q1, so.q2
Z1, Z2, lam, E = sp.symbols("Z1 Z2 lam E")
al, be, ga = sp.symbols("alpha beta gamma")
r1, r2, r12 = sp.sqrt(q1.dot(q1)), sp.sqrt(q2.dot(q2)), sp.sqrt((q1 - q2).dot(q1 - q2))


def grad(F, q):
    return sp.Matrix([sp.diff(F, v) for v in q])


def cross_op(u_op, v_op, F):
    """(u x v) F for vector operators given as functions F -> Matrix"""
    v = v_op(F)
    out = sp.zeros(3, 1)
    for a, b, c in itertools.permutations(range(3)):
        out[a] += sp.LeviCivita(a, b, c) * u_op(v[c])[b]
    return out


def runge_lenz(q, d, zeff, rr):
    """real form of 1/2 (p x L - L x p) - zeff q/r  for  -1/2 d^2 - zeff/r:   -1/2 [d x (q x d) - (q x d) x d] - zeff q/r"""
    L = lambda F: q.cross(d(F))
    return lambda F: -sp.Rational(1, 2) * (cross_op(d, L, F) - cross_op(L, d, F)) - zeff * q / rr * F


d1 = lambda F: grad(F, q1)
d2 = lambda F: grad(F, q2)
dr = lambda F: (grad(F, q1) - grad(F, q2)) / 2
L1 = lambda F: q1.cross(d1(F))
OPS = {
    "p2": (d2, "Po"),
    "L1": (L1, "Pe"),
    "A1": (runge_lenz(q1, d1, Z1, r1), "Po"),
    "A2": (runge_lenz(q2, d2, Z2, r2), "Po"),
    "L1xp2": (lambda F: cross_op(L1, d2, F), "Po"),
    "P": (lambda F: d1(F) + d2(F), "Po"),
    "Lrel": (lambda F: (q1 - q2).cross(dr(F)), "Pe"),
    "Arel": (runge_lenz(q1 - q2, dr, -lam / 2, r12), "Po"),
    "LrelxP": (lambda F: cross_op(lambda G: (q1 - q2).cross(dr(G)), lambda G: d1(G) + d2(G), F), "Po"),
}
toq = {X: so.xq, Y: so.yq, Z: so.zq}
a_, b_, c_ = sp.symbols("a_ b_ c_", positive=True)
config = dict(zip(list(q1) + list(q2), [a_, 0, 0, b_, c_, 0]))
back = {a_: sp.sqrt(X), b_: Z / sp.sqrt(X), c_: sp.sqrt((X * Y - Z**2) / X)}


def sector_symbol(name):
    """D: S -> B as {(k, (a, b, c)): coefficient(x, y, z)}, verified in Cartesian coordinates"""
    O, B = OPS[name]
    ex = sp.exp(al * so.xq + be * so.yq + ga * so.zq)
    v = (O(ex) / ex).applyfunc(sp.simplify)
    vc = v.subs(config)
    if B == "Po":
        c2 = vc[1] / c_
        cs = [(vc[0] - c2 * b_) / a_, c2]
        basis = [q1, q2]
    else:
        cs = [vc[2] / (a_ * c_)]
        basis = [so.N]
    canc = lambda e: e.replace(lambda u: u.is_Pow and u.exp.is_Rational and u.exp.q == 2,
                               lambda u: sp.Pow(sp.cancel(u.base), u.exp))
    cs = [sp.simplify(canc(sp.simplify(c).subs(back))) for c in cs]
    resid = v - sum((basis[k] * cs[k].subs(toq, simultaneous=True) for k in range(len(cs))), sp.zeros(3, 1))
    norm = lambda e: sp.simplify(e.replace(lambda u: u.is_Pow and u.exp.is_Rational and u.exp.q == 2,
                                           lambda u: sp.Pow(sp.expand(u.base), u.exp)))
    assert resid.applyfunc(norm) == sp.zeros(3, 1), name
    D = {}
    for k, c in enumerate(cs):
        for mon, cf in sp.Poly(sp.expand(c), al, be, ga).terms():
            D[(k, mon)] = sp.simplify(cf)
    return D, B


f = sp.Function("f")(X, Y, Z)
V = -Z1 / sp.sqrt(X) - Z2 / sp.sqrt(Y) + lam / sp.sqrt(X + Y - 2 * Z)


def Hsec(name, comps, sub):
    kin = so.Hsec_kinetic(name, comps)
    return [kin[j] + ((V - E).subs(sub)) * comps[j] for j in range(len(comps))]


def apply(D, n, g):
    out = [sp.Integer(0)] * n
    for (k, m), c in D.items():
        out[k] += c * (sp.diff(g, *[(v, e) for v, e in zip((X, Y, Z), m) if e]) if sum(m) else g)
    return out


def check_commute(D, B, sub):
    n = len(so.SECTORS[B]["basis"])
    lhs = Hsec(B, apply(D, n, f), sub)
    rhs = apply(D, n, Hsec("S", [f], sub)[0])
    return all(sp.simplify((l - r).subs(sub).doit()) == 0 for l, r in zip(lhs, rhs))


def reduce_S(D, sub):
    """D - A' Ht_S,  Ht_S = -H_S/(2x): removes d_x^2 (orders <= 2 only)"""
    n = max(k for k, m in D) + 1
    assert all(m[0] <= 2 and sum(m) <= 2 for k, m in D)
    Ht = -Hsec("S", [f], sub)[0] / (2 * X)
    Dred = {}
    for k in range(n):
        e = sp.expand((apply({km: c for km, c in D.items() if km[0] == k}, n, f)[k] - D.get((k, (2, 0, 0)), 0) * Ht).subs(sub).doit())
        for m in itertools.product(range(3), repeat=3):
            if sum(m) <= 2:
                dv = sp.diff(f, *[(v, e_) for v, e_ in zip((X, Y, Z), m) if e_]) if sum(m) else f
                c = sp.simplify(e.coeff(dv)) if sum(m) else None
                if sum(m):
                    e = sp.expand(e - e.coeff(dv) * dv)
                    if c != 0:
                        assert m[0] <= 1
                        Dred[(k, m)] = c
        c = sp.simplify(e / f)
        assert not c.has(sp.Derivative)
        if c != 0:
            Dred[(k, Z3)] = c
    return Dred


Z3 = (0, 0, 0)


def to_series(S, geo, pt, expr):
    """sympy expression in x, y, z (rational numbers, square roots of functions with rational square root at the base
    point) -> truncated series mod p"""
    r1_, r2_, r12_ = it.POINTS[pt]
    x0, y0, z0 = r1_**2, r2_**2, (r1_**2 + r2_**2 - r12_**2) / 2
    at = {X: sp.Rational(x0.numerator, x0.denominator), Y: sp.Rational(y0.numerator, y0.denominator),
          Z: sp.Rational(z0.numerator, z0.denominator)}

    def rec(e):
        if e.is_Rational:
            return S.const(Fraction(int(e.p), int(e.q)))
        if e == X:
            return geo["X"]
        if e == Y:
            return geo["Y"]
        if e == Z:
            return geo["Z"]
        if e.is_Add:
            out = S.zero
            for t in e.args:
                out = out + rec(t)
            return out
        if e.is_Mul:
            out = S.one
            for t in e.args:
                out = S.mul(out, rec(t))
            return out
        if e.is_Pow:
            base, ex = e.args
            assert ex.is_Rational and ex.q in (1, 2), e
            bs = rec(base)
            c0 = sp.nsimplify(base.subs(at))
            assert c0.is_Rational
            if ex.q == 1:
                h = bs if ex.p > 0 else S.inv(bs, Fraction(int(c0.q), int(c0.p)))
                k = abs(ex.p)
            else:
                s0 = sp.sqrt(c0)
                assert s0.is_Rational, (base, c0)
                isq = S.invsqrt(bs, Fraction(int(s0.q), int(s0.p)))
                k = abs(ex.p)
                h = isq if ex.p < 0 else S.mul(bs, isq)
            out = S.one
            for _ in range(k):
                out = S.mul(out, h)
            return out
        raise ValueError(e)

    return rec(sp.sympify(expr))


def rank_mod(vs, p):
    vs = [list(map(int, v)) for v in vs]
    rk = 0
    ncol = len(vs[0])
    for c in range(ncol):
        piv = next((i for i in range(rk, len(vs)) if vs[i][c] % p), None)
        if piv is None:
            continue
        vs[rk], vs[piv] = vs[piv], vs[rk]
        inv = pow(vs[rk][c], -1, p)
        for i in range(rk + 1, len(vs)):
            if vs[i][c] % p:
                fac = vs[i][c] * inv % p
                nz = [j for j in range(c, ncol) if vs[rk][j]]
                for j in nz:
                    vs[i][j] = (vs[i][j] - fac * vs[rk][j]) % p
        rk += 1
        if rk == len(vs):
            break
    return rk


# (limit, symbolic substitution, case indices of intertwiners.CASES, [(target, n, [operators])])
LIMITS = [
    ("Z1 only", {Z2: 0, lam: 0}, [2, 3], [("Pe", 1, ["L1"]), ("Po", 1, ["p2"]), ("Po", 2, ["p2", "A1", "L1xp2"])]),
    ("Z1, Z2", {lam: 0}, [4, 5], [("Pe", 1, ["L1"]), ("Po", 2, ["A1", "A2"])]),
    ("lam only", {Z1: 0, Z2: 0}, [6, 7], [("Pe", 1, ["Lrel"]), ("Po", 1, ["P"]), ("Po", 2, ["P", "Arel", "LrelxP"])]),
]

if __name__ == "__main__":
    def log(*a):
        print(*a)
        sys.stdout.flush()

    pts = [0, 1]
    primes = it.PRIMES[:2]
    sym = {}
    for name in OPS:
        sym[name] = sector_symbol(name)
        log(f"{name}: S -> {sym[name][1]}   (Cartesian identity verified)")
        for (k, m), c in sorted(sym[name][0].items()):
            log(f"    D[{k}] d^{m}: {c}")
    for limit, sub, cases, tests in LIMITS:
        log(f"\n== {limit} ==")
        red = {}
        for B, n, names in tests:
            for name in names:
                if name not in red:
                    D, B_ = sym[name]
                    assert B_ == B
                    ok = check_commute(D, B, sub)
                    red[name] = reduce_S({km: c.subs(sub) for km, c in D.items()}, sub)
                    log(f"{name}: H_{B} D = D H_S symbolically (generic f, symbolic couplings): {'OK' if ok else 'FAIL'}; "
                        f"reduced form has {len(red[name])} coefficients, order {max(sum(m) for k, m in red[name])}")
                    assert ok
            for ci in cases:
                tag, vals = it.CASES[ci]
                num = {Z1: sp.Rational(str(vals.get("Z1", 0))), Z2: sp.Rational(str(vals.get("Z2", 0))),
                       lam: sp.Rational(str(vals.get("lam", 0))), E: sp.Rational(str(vals.get("E", 0)))}
                for pt in pts:
                    for p in primes:
                        Dg = 4 * n + 4
                        sysm = it.System("S", B, n, Dg, pt, vals, p)
                        geo = it.geometry(sysm.S, pt)
                        vecs = []
                        bad = 0
                        for name in names:
                            ser = {(k, 0, m): to_series(sysm.S, geo, pt, c.subs(num)) for (k, m), c in red[name].items()}
                            v = sysm.vector(ser)
                            bad += sysm.residual(v)
                            vecs.append(v[::-1])  # low degree first
                        rk = rank_mod(vecs, p)
                        _, J = sysm.rank()
                        pl = it.plateau(J, n)
                        log(f"S->{B} n<={n} [{tag}] pt{pt} p={p} D={Dg}: {names} violated equations: {bad}; "
                            f"independent: {rk}; J plateau = {pl[0]} (D0={pl[1]}..{pl[2]})  "
                            f"{'OK' if bad == 0 and rk == len(names) and rk <= pl[0] else 'FAIL'}")
