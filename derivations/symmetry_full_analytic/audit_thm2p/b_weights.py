"""Audit of Theorem 2', script B: d_k(m) from the weight decomposition (Lemma P), exactly over Q.

Coordinates (rational, no i): w1, W = w2 + i w3, Wb = w2 - i w3 on C^3_w;  on the null cone of xi:
xi1 = a b, xi2 - i xi3 = a^2, xi2 + i xi3 = -b^2, and reduced polynomials of degree n in xi <-> binary forms of
degree 2n in (a, b).  xi.grad_w = a b d_1 - b^2 d_W + a^2 d_Wb  =: DD  on the cone.
Flat conformal Killing tensors of rank n: forms mu(w; a, b) of degree 2n, polynomial in w, with DD mu = 0.
theta_- = 2 b (a zb1 - b zb2) (weight -1), theta_+ = 2 a (b z1 + a z2) (weight +1)  [a_dictionary.py, 6].

Lemma P: {weight +m solutions of degree k} = {mu in CKT_{k+m} divisible by theta_-^m on the cone} / theta_-^m.
d_k(m) := dim of that space = rank(A) - rank(A K), A = coefficient matrix of a spanning set of CKT_{k+m},
K = the linear divisibility conditions (i) b^m | mu, (ii) (a zb1 - b zb2)^m | mu(w(q); a, b).
Nothing about the answer is assumed; CKT_n is spanned here by products of the 10 conformal Killing vectors, and its
dimension is checked against C(2n+3, 3) (so the span is all of CKT_n, given that classical dimension).
"""
import sys, itertools, pickle
from math import comb
from flint import fmpq_mpoly_ctx, Ordering, fmpq_mat, fmpq

ctx = fmpq_mpoly_ctx.get(('w1', 'W', 'Wb', 'a', 'b'), Ordering.lex)
w1, W, Wb, a, b = ctx.gens()
ctx2 = fmpq_mpoly_ctx.get(('z1', 'zb1', 'z2', 'zb2', 'a', 'b'), Ordering.lex)
z1, zb1, z2, zb2, A2, B2 = ctx2.gens()
ctx3 = fmpq_mpoly_ctx.get(('z1', 'zb1', 'z2', 'zb2'), Ordering.lex)
y1, yb1, y2, yb2 = ctx3.gens()


def DD(mu):
    return a * b * mu.derivative(0) - b**2 * mu.derivative(1) + a**2 * mu.derivative(2)


# symbols on the cone
x1, xp, xm = a * b, -b**2, a**2            # xi1, xi_+ = xi2 + i xi3, xi_- = xi2 - i xi3
wdotxi = w1 * x1 + (W * xm + Wb * xp) / 2
ww = w1**2 + W * Wb
CKV = [x1, xp, xm,                          # translations
       wdotxi,                              # dilation
       w1 * xp - W * x1, w1 * xm - Wb * x1, W * xm - Wb * xp,   # rotations
       2 * wdotxi * w1 - ww * x1, 2 * wdotxi * W - ww * xp, 2 * wdotxi * Wb - ww * xm]   # special conformal
assert all(DD(v) == 0 for v in CKV)
print("10 conformal Killing vectors: DD v = 0 on the cone: True")


def rowspace_basis(polys):
    """independent subset of a list of polynomials (exact)"""
    mons = {}
    rows = []
    for p in polys:
        d = p.to_dict()
        for k in d:
            mons.setdefault(k, len(mons))
        rows.append(d)
    M = fmpq_mat(len(mons), len(polys))       # columns = polys
    for j, d in enumerate(rows):
        for k, c in d.items():
            M[mons[k], j] = c
    R, rk = M.rref()
    piv = []
    r = 0
    for j in range(len(polys)):
        if r < rk and R[r, j] != 0:
            piv.append(j)
            r += 1
    assert len(piv) == rk
    return [polys[j] for j in piv]


CKT = {0: [ctx.from_dict({(0, 0, 0, 0, 0): 1})]}
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 5
for n in range(1, NMAX + 1):
    cand = [e * v for e in CKT[n - 1] for v in CKV]
    CKT[n] = rowspace_basis(cand)
    print("rank-%d CKT of flat C^3: dim of the span of products of CKVs = %d   (C(2n+3,3) = %d)" % (n, len(CKT[n]), comb(2 * n + 3, 3)), flush=True)
    assert len(CKT[n]) == comb(2 * n + 3, 3)

wq = (z1 * zb1 - z2 * zb2, 2 * zb1 * z2, 2 * z1 * zb2, A2, B2)


def conditions(mu, m, sign):
    """list of polynomials that must vanish for theta_{-sign}^m | mu.  sign=+1: weight +m (theta_-)."""
    out = []
    d = mu.to_dict()
    # (i) divisibility by b^m (theta_-) or a^m (theta_+)
    idx = 4 if sign > 0 else 3
    low = {k: c for k, c in d.items() if k[idx] < m}
    out.append(('i', low))
    muq = mu.compose(*wq, ctx=ctx2)
    for s in range(m):
        if sign > 0:      # root of a zb1 - b zb2: (a, b) = (zb2, zb1)
            val = muq.compose(y1, yb1, y2, yb2, yb2, yb1, ctx=ctx3)
            muq = muq.derivative(4)
        else:             # root of b z1 + a z2: (a, b) = (z1, -z2)
            val = muq.compose(y1, yb1, y2, yb2, y1, -y2, ctx=ctx3)
            muq = muq.derivative(5)
        out.append(('ii%d' % s, val.to_dict()))
    return out


def d_and_solutions(k, m, sign=+1, want=False):
    n = k + m
    basis = CKT[n]
    conds = [conditions(e, m, sign) for e in basis]
    keys = {}
    for cl in conds:
        for tag, d in cl:
            for mon in d:
                keys.setdefault((tag, mon), len(keys))
    K = fmpq_mat(len(basis), max(len(keys), 1))
    for j, cl in enumerate(conds):
        for tag, d in cl:
            for mon, c in d.items():
                K[j, keys[(tag, mon)]] = c
    rk = K.rank()
    dim = len(basis) - rk
    if not want:
        return dim
    # left null space of K
    # left null space of K: row-reduce [K | 1]; rows with zero K-part
    nb, nc = len(basis), K.ncols()
    Aug = fmpq_mat(nb, nc + nb)
    for i in range(nb):
        for j in range(nc):
            Aug[i, j] = K[i, j]
        Aug[i, nc + i] = 1
    R, _ = Aug.rref()
    sols = []
    for i in range(nb):
        if all(R[i, j] == 0 for j in range(nc)):
            mu = ctx.from_dict({})
            for t in range(nb):
                if R[i, nc + t] != 0:
                    mu = mu + R[i, nc + t] * basis[t]
            sols.append(mu)
    assert len(sols) == dim
    return dim, sols


print()
print("d_k(m): dimension of the weight-(+m) planar solutions of degree k  (rows k, columns m)")
table = {}
for k in range(0, 3):
    row = []
    for m in range(0, NMAX + 1):
        if k + m <= NMAX:
            dp = d_and_solutions(k, m, +1)
            dm = d_and_solutions(k, m, -1)
            assert dp == dm, (k, m, dp, dm)
            table[(k, m)] = dp
            row.append("%4d" % dp)
        else:
            row.append("   .")
    print("  k = %d: " % k + " ".join(row), flush=True)
print("(weight -m via theta_+ gives the same dimensions: checked)")
print("README claims d_k(0) = 1, 10, 35; d_k(1) = 0, 4, 20; d_k(2) = 0, 1, 10.")

pairs = {  # weights occurring on planar configurations (plane normal e_z)
    'S': [0], 'Po': [1, -1], 'Pe': [0], 'De': [2, 0, -2], 'Do': [1, -1], 'Fo': [3, 1, -1, -3], 'Fe': [2, 0, -2]}
print()
print("predicted dim K_k(S -> S') = sum over weights (m', m) of d_k(|m' - m|):")
for s, sp_ in [('S', 'S'), ('S', 'Pe'), ('Pe', 'Pe'), ('S', 'Po'), ('Po', 'Pe'), ('S', 'Do'), ('Po', 'Po'), ('S', 'De'),
               ('Po', 'De'), ('Pe', 'De'), ('Po', 'Do'), ('De', 'De'), ('S', 'Fo'), ('Po', 'Fo')]:
    out = []
    for k in range(3):
        try:
            out.append(str(sum(table[(k, abs(mp - m))] for mp in pairs[sp_] for m in pairs[s])))
        except KeyError:
            out.append('.')
    print("  %-3s -> %-3s: %s" % (s, sp_, ", ".join(out)))

# explicit solutions: lambda = mu / theta^m as binary forms of degree 2k with coefficients polynomial in q
print()
store = {}
for (k, m) in [(1, 1), (1, 2), (2, 1), (2, 2), (0, 0), (1, 0), (2, 0)]:
    if k + m > NMAX:
        continue
    for sign in (+1, -1):
        dim, sols = d_and_solutions(k, m, sign, want=True)
        lam = []
        for mu in sols:
            muq = mu.compose(*wq, ctx=ctx2)
            if sign > 0:
                den = (2 * B2 * (A2 * zb1 - B2 * zb2))**m
            else:
                den = (2 * A2 * (B2 * z1 + A2 * z2))**m
            q, r = divmod(muq, den)
            assert r == 0          # exact division in Q[z, zb, a, b]: no denominators in q at all
            lam.append(q)
        store[(k, m, sign)] = [{kk: (int(c.p), int(c.q)) for kk, c in l.to_dict().items()} for l in lam]
        if (k, m) in [(1, 1), (1, 2)] and sign > 0:
            print("weight +%d, degree %d: lambda = mu/theta_-^%d, exact division, coefficients POLYNOMIAL in (z, zb):" % (m, k, m))
            for l in lam:
                print("    ", l)
pickle.dump(store, open('b_solutions.pkl', 'wb'))
print("all quotients mu/theta^m are polynomial in the planar Cartesian coordinates (Gauss); saved b_solutions.pkl")
