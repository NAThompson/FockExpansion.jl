"""Lower bounds from known symmetry operators, for comparison with brute_force_r6.py.

For each coupling pattern the known commuting operators are listed by their generators:
   first-order fields (the complete list of first_order_r6.py), and second-order generators that are
   not products (Runge-Lenz vectors, one-electron energies).
The number of symmetries of order <= n modulo A H is at least

    sum_{k <= n} rank { principal symbols of the known operators of order exactly k, modulo |xi|^2 },

because operators whose principal symbols are independent modulo the symbol |xi|^2 of H are independent
modulo A H + (lower order).  Principal symbols are polynomials in (x, xi) (the Coulomb terms of the
Runge-Lenz vectors are of order 0 and do not enter); the symbol of a product is the product of the
symbols.  They are reduced with xi_1^2 -> -(xi_2^2 + ... + xi_6^2) and the rank of the coefficient vectors
is computed modulo a prime (rank mod p <= rank over Q: a valid lower bound).

Known operators used (all commute with H; H = h1 + h2' etc. as indicated):
   kinetic, E = 0 : 28 conformal Killing fields (Eastwood: the products exhaust the symmetries)
   kinetic, E != 0: 21 Killing fields (translations, rotations of R^6)
   Z1 only        : L1 (3), L2 (3), p2 (3);  order 2: Runge-Lenz A1 = p1 x L1 - Z1 q1/r1 (3)
                    [h1 = H + E - p2^2/2 is a product modulo H]
   Z1, Z2         : L1, L2;  order 2: A1, A2, h1 (h2 = E - h1 modulo H)
   lam only       : P = p1 + p2, L_R = R x P, L_r = r x p_r;  order 2: relative Runge-Lenz
                    (R = (q1+q2)/2, r = q1 - q2, p_r = (p1 - p2)/2)
   Z1 and lam     : L = L1 + L2 only
Order 3 uses products of three first-order fields and (order-2 generator) x (first-order field).

usage: python known_symmetries_r6.py [nmax=3]  -> out_known_symmetries_r6.txt
"""
import sys
import os
import itertools
from flint import fmpz_mpoly_ctx, Ordering, nmod_mat

PR = 2**61 - 1
names = [f"x{i+1}" for i in range(6)] + [f"k{i+1}" for i in range(6)]
ctx = fmpz_mpoly_ctx.get(names, Ordering.lex)
g = ctx.gens()
X, K = list(g[:6]), list(g[6:])
ZERO = ctx.from_dict({})


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot(a, b):
    return sum((u * v for u, v in zip(a, b)), ZERO)


q1, q2, p1, p2 = X[:3], X[3:], K[:3], K[3:]
L1, L2 = cross(q1, p1), cross(q2, p2)
A1 = [q1[i] * dot(p1, p1) - p1[i] * dot(q1, p1) for i in range(3)]
A2 = [q2[i] * dot(p2, p2) - p2[i] * dot(q2, p2) for i in range(3)]
h1 = dot(p1, p1)
# centre of mass / relative (factors 2 cleared: symbols up to scale)
Rcm = [q1[i] + q2[i] for i in range(3)]
rel = [q1[i] - q2[i] for i in range(3)]
Pcm = [p1[i] + p2[i] for i in range(3)]
prel = [p1[i] - p2[i] for i in range(3)]
LR, Lr = cross(Rcm, Pcm), cross(rel, prel)
Arel = [rel[i] * dot(prel, prel) - prel[i] * dot(rel, prel) for i in range(3)]
Ltot = [L1[i] + L2[i] for i in range(3)]
transl = list(K)
rot = [X[i] * K[j] - X[j] * K[i] for i, j in itertools.combinations(range(6), 2)]
dil = [dot(X, K)]
xx = dot(X, X)
spec = [X[i] * dot(X, K) * 2 - K[i] * xx for i in range(6)]

CASES = [
    ("kinetic only, E = 0", transl + rot + dil + spec, []),
    ("kinetic only, E != 0", transl + rot, []),
    ("Z1 only", L1 + L2 + p2, A1),
    ("Z1, Z2 (lam = 0)", L1 + L2, A1 + A2 + [h1]),
    ("lam only", Pcm + LR + Lr, Arel),
    ("Z1, lam (Z2 = 0)", Ltot, []),
    ("helium / generic (Z1, Z2, lam)", Ltot, []),
]


def reduce_cone(poly):
    """xi_1^2 -> -(xi_2^2 + ... + xi_6^2); returns {monomial: coeff} with xi_1-degree <= 1."""
    out = {}
    todo = dict(poly.to_dict())
    while todo:
        m, c = todo.popitem()
        c = int(c)
        if m[6] < 2:
            out[m] = out.get(m, 0) + c
            continue
        for t in range(7, 12):
            mm = list(m)
            mm[6] -= 2
            mm[t] += 2
            mm = tuple(mm)
            todo[mm] = todo.get(mm, 0) - c
    return {m: c for m, c in out.items() if c}


def rank_mod_cone(polys):
    vecs = [reduce_cone(p) for p in polys]
    rows = {}
    for v in vecs:
        for m in v:
            rows.setdefault(m, len(rows))
    if not rows:
        return 0
    ent = [0] * (len(vecs) * len(rows))
    for j, v in enumerate(vecs):
        for m, c in v.items():
            ent[j * len(rows) + rows[m]] = c % PR
    return nmod_mat(len(vecs), len(rows), ent, PR).rank()


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "out_known_symmetries_r6.txt"), "w")

    def log(s):
        print(s)
        print(s, file=out)
        out.flush()

    log("known symmetries: rank of the principal symbols modulo |xi|^2, by exact order; cumulative = lower bound")
    log(f"(rank modulo p = {PR}; lower bound for the rank over Q)")
    for tag, first, second in CASES:
        r = [1, rank_mod_cone(first)]
        deg2 = [a * b for a, b in itertools.combinations_with_replacement(first, 2)] + list(second)
        r.append(rank_mod_cone(deg2))
        if nmax >= 3:
            deg3 = [a * b * c for a, b, c in itertools.combinations_with_replacement(first, 3)]
            deg3 += [s * f for s in second for f in first]
            r.append(rank_mod_cone(deg3))
        cum = list(itertools.accumulate(r))
        log(f"{tag:32s} generators: {len(first)} of order 1, {len(second)} of order 2;  by order 0..{len(r)-1}: {r};"
            f"  order <= n: {cum}")
