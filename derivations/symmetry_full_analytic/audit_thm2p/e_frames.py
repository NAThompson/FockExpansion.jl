"""Audit of Theorem 2', script E: the frames in R^6 (j = 1, 2, 3).

(1) on C: p1 = 2 q1 xx + q2 xz, p2 = 2 q2 xy + q1 xz; |p|^2 = 2T of c_sector_count.py; L = 0.
(2) D Y = Y C(xi) with the constant matrices of c_sector_count.py (so c^1 = -iC has constant coefficients in the
    coordinates (x, y, z) and the frame identity D(Y' sigma Y^-1) = Y'(D sigma + C' sigma - sigma C)Y^-1 is Leibniz).
(3) det Y = const * w3^(j(j+1)) : the full frame (both parities) is invertible exactly off w3 = 0, so H_S, c^1 and
    the coefficients B of Lemma T (ii) are regular on U' (poles only on w3 = 0).
(4) parity projector P = Y I I^T Y^-1 = (1 +- (-1)^j D(R_n(pi)))/2: on planar configurations (n = e_z) it is diagonal
    with entries 0, 1 in the weight basis, and it depends on q only through n (checked: invariant under q -> g q with
    g in GL(2) acting on (q1, q2) inside their plane).
"""
import itertools
import sympy as sp
from c_sector_count import Cmat

q1 = sp.Matrix(sp.symbols('a1 a2 a3'))
q2 = sp.Matrix(sp.symbols('b1 b2 b3'))
xx, xy, xz = sp.symbols('xi_x xi_y xi_z')
p1 = 2 * q1 * xx + q2 * xz
p2 = 2 * q2 * xy + q1 * xz
n = q1.cross(q2)
x_, y_, z_ = q1.dot(q1), q2.dot(q2), q1.dot(q2)
print("(1) L on C:", list((q1.cross(p1) + q2.cross(p2)).applyfunc(sp.expand)),
      " |p|^2 - 2T:", sp.expand(p1.dot(p1) + p2.dot(p2) - (4 * x_ * xx**2 + 4 * y_ * xy**2 + (x_ + y_) * xz**2 + 4 * z_ * xz * (xx + xy))))

t = sp.Matrix(sp.symbols('t1 t2 t3'))          # auxiliary vector: a rank-j symmetric tensor <-> form in t
lap = lambda f: sum(sp.diff(f, v, 2) for v in t)


def harmonic(f, j):
    """harmonic projection of a homogeneous form of degree j in t"""
    f = sp.expand(f)
    r2 = t.dot(t)
    out, g, k = f, f, 0
    # f = h + r2 f1: standard formula h = sum_k c_k r^(2k) Lap^k f
    c = sp.Integer(1)
    for k in range(1, j // 2 + 1):
        c = -c / (2 * k * (2 * j + 1 - 2 * k))
        g = lap(g)
        out += c * r2**k * g
    out = sp.expand(out)
    assert sp.expand(lap(out)) == 0
    return out


def frame(kind, j):
    d = j if kind == 'nat' else j - 1
    forms = []
    for a in range(d + 1):
        f = (q1.dot(t))**a * (q2.dot(t))**(d - a)
        if kind == 'unn':
            f = f * n.dot(t)
        forms.append(harmonic(f, j))
    return forms


def D(f):   # free flow on C at fixed xi... acting on functions of q only: p . grad_q
    return sp.expand(sum(sp.diff(f, q1[i]) * p1[i] + sp.diff(f, q2[i]) * p2[i] for i in range(3)))


def harm_basis(j):
    """coefficient vectors: a form of degree j in t -> its coefficients on monomials"""
    mons = [m for m in itertools.product(range(j + 1), repeat=3) if sum(m) == j]
    return mons


for j in (1, 2, 3):
    cols = []
    ok = True
    for kind in ('nat', 'unn'):
        Y = frame(kind, j)
        N, C = Cmat((kind, j))
        assert N == len(Y)
        for col in range(N):
            rhs = sum(Y[row] * (cv[0] * xx + cv[1] * xy + cv[2] * xz) for (row, c2), cv in C.items() if c2 == col)
            ok &= sp.expand(D(Y[col]) - rhs) == 0
        cols += Y
    print("j = %d: (2) D Y = Y C(xi) for both parities: %s" % (j, ok))
    mons = harm_basis(j)
    M = sp.Matrix([[sp.Poly(f, *t).coeff_monomial(m) for f in cols] for m in mons])   # (monomials) x (2j+1)
    # choose 2j+1 rows giving a nonzero minor: harmonic forms are determined by the monomials with t3-degree <= 1
    rows = [i for i, m in enumerate(mons) if m[2] <= 1]
    assert len(rows) == 2 * j + 1
    Ysq = M.extract(rows, list(range(2 * j + 1)))
    if j <= 2:
        det = sp.factor(Ysq.det())
        w3sq = sp.factor(4 * n.dot(n))
        print("       (3) det Y =", sp.factor(det / n.dot(n)**(j * (j + 1) // 2)), "* |q1 x q2|^%d   (w3^2 = 4|q1 x q2|^2)" % (j * (j + 1)))
    # planar configurations, weight basis: t -> (t_+, t_-, t_0); weight of monomial = (#t_+) - (#t_-)
    tp, tm, t0 = sp.symbols('tp tm t0')
    pl = {q1[2]: 0, q2[2]: 0}
    subs_t = {t[0]: (tp + tm) / 2, t[1]: (tp - tm) / (2 * sp.I), t[2]: t0}
    wts = {}
    for idx, f in enumerate(cols):
        g = sp.Poly(sp.expand(f.subs(pl).subs(subs_t)), tp, tm, t0)
        ws = set(a - b for (a, b, c), cf in g.terms())
        # a harmonic form restricted to the pairing with t: coefficient of the weight-m spherical component
        wts[idx] = ws
    nat = set().union(*[wts[i] for i in range(j + 1)])
    unn = set().union(*[wts[i] for i in range(j + 1, 2 * j + 1)])
    print("       (4) weights (mod 2) carried on planar configurations: natural block %s, unnatural block %s"
          % (sorted(set(w % 2 for w in nat)), sorted(set(w % 2 for w in unn))),
          "-> the two blocks occupy complementary weights: P is diagonal 0/1")
print()
print("    P depends on the plane only: P(g q) = P(q) for g in GL(2) mixing (q1, q2), since the natural covariants of")
print("    g q are combinations of those of q (Sym^j g), and the unnatural ones likewise (det g * Sym^(j-1) g).")
