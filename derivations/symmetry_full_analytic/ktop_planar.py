"""Helper for ktop.py: the planar / Kustaanheimo-Stiefel side.  Everything over Q.

Complex planar coordinates as independent variables: a_i = z_i = q_ix + i q_iy (weight +1), b_i = conj z_i (weight -1).
   x = a1 b1, y = a2 b2, z = (a1 b2 + a2 b1)/2, om := b1 a2 - a1 b2 = i w3,  om^2 = 4(z^2 - x y);
   w1 = x - y, wp := w2 + i w3 = 2 b1 a2 = 2z + om, wm := w2 - i w3 = 2 a1 b2 = 2z - om, |w| = x + y.
Covector xi.dw = c1 dw1 + cp dwp + cm dwm;  |xi_w|^2 = c1^2 + 4 cp cm;  null cone: c1 = A B, cp = A^2/2, cm = -B^2/2.
On {J = 0}: conj(P1)/2 = c1 b1 + 2 cm b2 = B L,  conj(P2)/2 = A L,  P1/2 = A L', P2/2 = -B L',
   L = A b1 - B b2 (weight -1),  L' = B a1 + A a2 (weight +1),  L L' = xi.w.
Flat conformal Killing tensors restricted to the cone = polynomials in the twistor coordinates
   (A, B, Om1 = B w1 + A wp, Om2 = A w1 - B wm).
"""
import itertools
import random
from fractions import Fraction
from math import comb
import sympy as sp
from sympy.printing.pycode import PythonCodePrinter
from flint import fmpz_mat, fmpq_mat, fmpq
from ktop_eq import X, Y, Z, XI, G, Csym, reduce_mod_g

a1, a2, b1, b2, A, B = sp.symbols("a1 a2 b1 b2 A B")
OM = sp.Symbol("om")  # om = i w3
W1, WP, WM = a1 * b1 - a2 * b2, 2 * b1 * a2, 2 * a1 * b2
OM1, OM2 = B * W1 + A * WP, A * W1 - B * WM
L, LP = A * b1 - B * b2, B * a1 + A * a2
OM_REL = OM**2 - 4 * (Z**2 - X * Y)
DOM = {X: -2 * Y / OM, Y: -2 * X / OM, Z: 4 * Z / OM}  # d om / d(x, y, z)
# (c1, cp, cm) in terms of xi_(x,y,z):  xi_(xyz) = (dW/d(x,y,z))^T c,  W = (x - y, 2z + om, 2z - om)
C1 = (X * XI[0] - Y * XI[1]) / (X + Y)
_d = -OM * (XI[0] + XI[1]) / (2 * (X + Y))  # cp - cm
_s = XI[2] / 2 + Z * (XI[0] + XI[1]) / (X + Y)  # cp + cm
CP, CM = (_s + _d) / 2, (_s - _d) / 2
GAUGE = {a1: 1, b1: X, a2: (2 * Z + OM) / (2 * X), b2: (2 * Z - OM) / 2}  # a section of the circle bundle

# frames: rows = weights m about the normal, columns = sector components
WEIGHTS = {"S": [0], "Po": [1, -1], "Pe": [0], "De": [2, 0, -2], "Do": [1, -1]}
om_ab = b1 * a2 - a1 * b2
FRAME = {
    "S": sp.Matrix([[1]]),
    "Po": sp.Matrix([[a1, a2], [b1, b2]]),
    "Pe": sp.Matrix([[om_ab]]),
    "De": sp.Matrix([[a1**2, a1 * a2, a2**2], [a1 * b1, (a1 * b2 + a2 * b1) / 2, a2 * b2], [b1**2, b1 * b2, b2**2]]),
    "Do": sp.Matrix([[om_ab * a1, om_ab * a2], [om_ab * b1, om_ab * b2]]),
}


def d_formula(k, m):
    return comb(2 * k - m + 3, 3) if m <= 2 * k else 0


def predicted(Asec, Bsec, k):
    blocks = [(mp, m, d_formula(k, abs(mp - m))) for mp in WEIGHTS[Bsec] for m in WEIGHTS[Asec]]
    return sum(b[2] for b in blocks), blocks


# ---- brute force: dim {twistor polynomials of degree 2(k+m) divisible by theta^m = (2 B L)^m on the cone} ----
def _series_mul(p, q, m):
    r = [0] * m
    for i, u in enumerate(p):
        if u:
            for j, v in enumerate(q[:m - i]):
                r[i + j] += u * v
    return r


def _series_pow(p, e, m):
    r = [1] + [0] * (m - 1)
    for _ in range(e):
        r = _series_mul(r, p, m)
    return r


def d_brute(k, m, rng):
    """nullity of exact sampled vanishing conditions (an upper bound for the dimension; exact rank over Q)"""
    deg = 2 * (k + m)
    mons = [e for e in itertools.product(range(deg + 1), repeat=4) if sum(e) == deg]
    if m == 0:
        return len(mons)
    rows = []
    npts = len(mons) // m + 12
    for _ in range(npts):
        va1, va2, vb1, vb2 = (rng.randint(-9, 9) or 1 for _ in range(4))
        w1, wp, wm = va1 * vb1 - va2 * vb2, 2 * vb1 * va2, 2 * va1 * vb2
        for mode in (0, 1):
            if mode == 0:  # order m at B = 0:  (A, B) = (1, t)
                sA, sB = [1, 0], [0, 1]
            else:  # order m at L = 0:  (A, B) = (b2 + t, b1)
                sA, sB = [vb2, 1], [vb1, 0]
            sA, sB = (sA + [0] * m)[:m], (sB + [0] * m)[:m]
            s1 = [w1 * u + wp * v for u, v in zip(sB, sA)]
            s2 = [w1 * v - wm * u for u, v in zip(sB, sA)]
            pw = [[_series_pow(s, e, m) for e in range(deg + 1)] for s in (sA, sB, s1, s2)]
            vals = [_series_mul(_series_mul(pw[0][e[0]], pw[1][e[1]], m), _series_mul(pw[2][e[2]], pw[3][e[3]], m), m)
                    for e in mons]
            for j in range(m):
                rows.append([v[j] for v in vals])
    return len(mons) - fmpz_mat(rows).rank()


# ---- conversion of a planar solution to sigma(x, y, z, om; xi) ----
def lift(expr):
    """polynomial of even degree in (A, B) -> polynomial in xi_(x,y,z) (a representative modulo g)"""
    P = sp.Poly(sp.expand(expr), A, B)
    out = 0
    for (i, j), c in P.terms():
        assert (i + j) % 2 == 0
        if i >= j:
            out += c * C1**j * (2 * CP)**((i - j) // 2)
        else:
            out += c * C1**i * (-2 * CM)**((j - i) // 2)
    return out


def twistor_monos(deg):
    return [A**e[0] * B**e[1] * OM1**e[2] * OM2**e[3] for e in itertools.product(range(deg + 1), repeat=4) if sum(e) == deg]


def block_solutions(Asec, Bsec, k, mp, m):
    """all predicted solutions with only the (mp, m) entry of lambda nonzero, as matrices sigma(x, y, z, om; xi)"""
    dw = mp - m
    if abs(dw) > 2 * k:
        return []
    YA, YB = FRAME[Asec], FRAME[Bsec]
    col = YB.inv()[:, WEIGHTS[Bsec].index(mp)]
    row = YA[WEIGHTS[Asec].index(m), :]
    pref = (LP if dw > 0 else L)**abs(dw)
    out = []
    for nu in twistor_monos(2 * k - abs(dw)):
        lam = lift(pref * nu)
        sig = (col * lam * row).applyfunc(lambda e: (sp.factor if k <= 1 else sp.together)(sp.together(e.subs(GAUGE))))
        out.append(sig)
    return out


def Dtot(e, v):
    return sp.diff(e, v) + DOM[v] * sp.diff(e, OM)


def residual(Asec, Bsec, sig):
    """E[sigma] with om treated as the function i w3 of (x, y, z)"""
    xs = (X, Y, Z)
    tr = sig.applyfunc(lambda e: sum(sp.diff(G, XI[i]) * Dtot(e, xs[i]) - sp.diff(G, xs[i]) * sp.diff(e, XI[i])
                                     for i in range(3)))
    return -sp.Rational(1, 2) * tr + Csym(Bsec) * sig - sig * Csym(Asec)


def is_zero_mod(e):
    """exact: e (rational in x, y, z, om; polynomial in xi) == 0 modulo om^2 = 4(z^2 - xy) and modulo g"""
    num = sp.numer(sp.together(e))
    num = sp.rem(sp.expand(num), OM_REL, OM)
    return sp.expand(reduce_mod_g(num)) == 0


class _FracPrinter(PythonCodePrinter):
    def _print_Rational(self, expr):
        return f"Fraction({expr.p}, {expr.q})"


def fraction_fn(args, exprs):
    return sp.lambdify(args, exprs, modules=[{"Fraction": Fraction}], printer=_FracPrinter(), cse=True)


def rational_point(rng):
    """a rational point of om^2 = 4(z^2 - xy) (from rational a, b) and a rational null covector"""
    while True:
        va1, va2, vb1, vb2 = (Fraction(rng.randint(1, 9), rng.randint(1, 5)) * rng.choice((1, -1)) for _ in range(4))
        x, y, z, om = va1 * vb1, va2 * vb2, (va1 * vb2 + va2 * vb1) / 2, vb1 * va2 - va1 * vb2
        assert om**2 == 4 * (z * z - x * y)
        if x + y != 0 and om != 0:
            break
    return x, y, z, om


def null_covector(pt, rng):
    x, y, z, om = pt
    vA, vB = Fraction(rng.randint(-7, 7) or 1), Fraction(rng.randint(-7, 7) or 2, rng.randint(1, 3))
    c1, cp, cm = vA * vB, vA * vA / 2, -vB * vB / 2
    xi = (c1 - 2 * y * (cp - cm) / om, -c1 - 2 * x * (cp - cm) / om, 2 * (cp + cm) + 4 * z * (cp - cm) / om)
    assert 4 * x * xi[0]**2 + 4 * y * xi[1]**2 + (x + y) * xi[2]**2 + 4 * z * xi[2] * (xi[0] + xi[1]) == 0
    return xi


def check_family(Asec, Bsec, k, rng, symbolic):
    """build all predicted solutions; verify E == 0 mod g (symbolically, or exactly at random rational points of the
    null-cone bundle); rank of the family (exact, from values of the reduced forms at rational points).
    returns (#solutions, #verified, rank, mode, example)"""
    total, blocks = predicted(Asec, Bsec, k)
    sols = []
    for mp, m, _ in blocks:
        sols += block_solutions(Asec, Bsec, k, mp, m)
    assert len(sols) == total
    if not sols:
        return 0, 0, 0, "-", None
    nB, nA = sols[0].shape
    args = (X, Y, Z, OM) + tuple(XI)
    pts = [rational_point(rng) for _ in range(3)]
    ok = 0
    for sig in sols:
        res = residual(Asec, Bsec, sig)
        if symbolic:
            good = all(is_zero_mod(e) for e in res)
        else:
            f = fraction_fn(args, list(res))
            good = True
            for pt in pts:
                for _ in range(2 * k + 4):  # a binary form of degree 2k + 2 vanishing at 2k + 4 points is zero
                    xi = null_covector(pt, rng)
                    good = good and all(v == 0 for v in f(*pt, *xi))
        ok += good
    # rank: values on the null cone (sigma is defined modulo g), enough random points
    f = fraction_fn(args, [list(s) for s in sols])
    need = max(b[2] for b in blocks) + 6  # each block (m', m) is one scalar function on the cone bundle
    cols = []
    for _ in range(need):
        pt = rational_point(rng)
        xi = null_covector(pt, rng)
        vals = f(*pt, *xi)
        for e in range(nA * nB):
            cols.append([Fraction(v[e]) for v in vals])
    M = fmpq_mat(len(cols), total, [fmpq(v.numerator, v.denominator) for c in cols for v in c])
    return total, ok, M.rank(), ("symbolic" if symbolic else "points"), sols
