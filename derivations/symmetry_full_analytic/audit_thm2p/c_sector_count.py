"""Audit of Theorem 2', script C: dim K_k(S -> S') from the twisted top-order equation itself, no structure assumed.

Triangle coordinates u = (x, y, z) = (r1^2, r2^2, q1.q2), momenta xi = (xx, xy, xz).  On C = {L = 0}:
p1 = 2 q1 xx + q2 xz,  p2 = 2 q2 xy + q1 xz   (p = sum xi_u grad u),  so
2T = |p|^2 = 4x xx^2 + 4y xy^2 + (x + y) xz^2 + 4z xz (xx + xy)                     (polynomial coefficients)
and for the polynomial covariants (natural: q1^a q2^(j-a), harmonic part; unnatural: (q1 x q2) (x) q1^a q2^(j-1-a))
D Y = Y C(xi) with C(xi) a CONSTANT matrix, linear in xi (Leibniz; D(q1 x q2) = 2(xx + xy) q1 x q2).
[This is D Y = i Y c^1 of [SF 3]: the first-order coupling of H_S is c^1 = -i C.]
Twisted conformal Killing equation (README (6.1), Phi = 0), exactly:
        {2T, sigma} + 2 (C' sigma - sigma C) = rho * 2T,      sigma N' x N of degree k in xi, rho of degree k - 1.
Unknown Taylor coefficients of sigma (reduced: degree <= 1 in xz) to order M and of rho to order M - 1 at a rational
base point; equations to order M - 1.  dim of the projection of the solution space of the truncated system onto the
m-jets of sigma is an upper bound for dim K_k as soon as m-jets determine a solution (m >= 2k: Lemma FT, N = 2k + 1);
it is computed as (nullity of A) - (nullity of A on the columns outside the m-jet), two exact ranks over Q
(or mod p = 2^61 - 1 with --modp: rank mod p <= rank over Q).
"""
import sys, itertools
from flint import fmpz_mat, nmod_mat

BASE = (2, 3, 1)
P = 2**61 - 1


def Cmat(sector):
    """C[(row, col)] = (cx, cy, cz): coefficients of xx, xy, xz.  D Y_col = sum_row Y_row C[row, col]."""
    kind, j = sector
    d = j if kind == 'nat' else j - 1          # degree in (q1, q2) of the polynomial factor
    C = {}
    for a in range(d + 1):                     # a = power of q1
        diag = [2 * a, 2 * (d - a), 0]
        if kind == 'unn':
            diag[0] += 2
            diag[1] += 2
        C[(a, a)] = tuple(diag)
        if a >= 1:                             # q1 -> q2 xz : q1^(a-1) q2^(d-a+1)
            C[(a - 1, a)] = (0, 0, a)
        if a <= d - 1:                         # q2 -> q1 xz
            C[(a + 1, a)] = (0, 0, d - a)
    return d + 1, C


SECT = {'S': ('nat', 0), 'Po': ('nat', 1), 'Pe': ('unn', 1), 'De': ('nat', 2), 'Do': ('unn', 2), 'Fo': ('nat', 3), 'Fe': ('unn', 3)}

# 2T as dict: (taylor exps (3), xi exps (3)) -> coeff, in shifted coordinates X = x - x0 etc.
x0, y0, z0 = BASE
T2 = {}


def addT(c, te, xe):
    T2[(te, xe)] = T2.get((te, xe), 0) + c


for te, cu in (((0, 0, 0), x0), ((1, 0, 0), 1)):
    addT(4 * cu, te, (2, 0, 0))
    addT(cu, te, (0, 0, 2))
for te, cu in (((0, 0, 0), y0), ((0, 1, 0), 1)):
    addT(4 * cu, te, (0, 2, 0))
    addT(cu, te, (0, 0, 2))
for te, cu in (((0, 0, 0), z0), ((0, 0, 1), 1)):
    addT(4 * cu, te, (1, 0, 1))
    addT(4 * cu, te, (0, 1, 1))


def mons(deg, nv=3):
    return [e for e in itertools.product(range(deg + 1), repeat=nv) if sum(e) == deg]


def mons_le(deg):
    return [e for e in itertools.product(range(deg + 1), repeat=3) if sum(e) <= deg]


def add(t, s):
    return tuple(i + j for i, j in zip(t, s))


def dec(t, i):
    return t[:i] + (t[i] - 1,) + t[i + 1:]


def bracket_T2(te, xe):
    """{2T, X^te xi^xe} = sum_u d_xi_u(2T) d_u(.) - d_u(2T) d_xi_u(.)  as dict"""
    out = {}
    for (tt, tx), c in T2.items():
        for u in range(3):
            if tx[u] > 0 and te[u] > 0:
                key = (add(tt, dec(te, u)), add(dec(tx, u), xe))
                out[key] = out.get(key, 0) + c * tx[u] * te[u]
            if tt[u] > 0 and xe[u] > 0:
                key = (add(dec(tt, u), te), add(tx, dec(xe, u)))
                out[key] = out.get(key, 0) - c * tt[u] * xe[u]
    return out


def build(src, dst, k, M):
    N, C = Cmat(SECT[src])
    Np, Cp = Cmat(SECT[dst])
    sig_x = [e for e in mons(k) if e[2] <= 1]
    rho_x = mons(k - 1) if k >= 1 else []
    tay_s = mons_le(M)
    tay_r = mons_le(M - 1)
    tay_e = set(tay_r)
    col = {}
    for l in range(Np):
        for i in range(N):
            for xe in sig_x:
                for te in tay_s:
                    col[('s', l, i, xe, te)] = len(col)
    ns = len(col)
    for l in range(Np):
        for i in range(N):
            for xe in rho_x:
                for te in tay_r:
                    col[('r', l, i, xe, te)] = len(col)
    row = {}
    entries = {}

    def put(l, i, xe, te, cidx, c):
        if te not in tay_e or c == 0:
            return
        r = row.setdefault((l, i, xe, te), len(row))
        entries[(r, cidx)] = entries.get((r, cidx), 0) + c

    for (kind, l, i, xe, te), cidx in col.items():
        if kind == 's':
            for (t2, x2), c in bracket_T2(te, xe).items():
                put(l, i, x2, t2, cidx, c)
            # 2 C' sigma: (C' sigma)_{l2, i} = sum_l C'[l2, l] sigma_{l, i}
            for (l2, l1), cv in Cp.items():
                if l1 == l:
                    for u in range(3):
                        if cv[u]:
                            put(l2, i, add(xe, tuple(int(t == u) for t in range(3))), te, cidx, 2 * cv[u])
            # - 2 sigma C: (sigma C)_{l, i2} = sum_i sigma_{l, i} C[i, i2]
            for (i1, i2), cv in C.items():
                if i1 == i:
                    for u in range(3):
                        if cv[u]:
                            put(l, i2, add(xe, tuple(int(t == u) for t in range(3))), te, cidx, -2 * cv[u])
        else:
            for (tt, tx), c in T2.items():
                put(l, i, add(tx, xe), add(tt, te), cidx, -c)
    return col, ns, len(row), entries


def rank_of(entries, nrows, cols_keep, modp):
    cmap = {c: j for j, c in enumerate(cols_keep)}
    if not cmap:
        return 0
    if modp:
        A = nmod_mat(nrows, len(cmap), P)
    else:
        A = fmpz_mat(nrows, len(cmap))
    for (r, c), v in entries.items():
        if c in cmap:
            A[r, cmap[c]] = v % P if modp else v
    return A.rank()


def proj_dim(src, dst, k, M, m, modp=False):
    col, ns, nrows, entries = build(src, dst, k, M)
    allc = list(range(len(col)))
    low = set(c for key, c in col.items() if key[0] == 's' and sum(key[4]) <= m)
    high = [c for c in allc if c not in low]
    rA = rank_of(entries, nrows, allc, modp)
    rH = rank_of(entries, nrows, high, modp)
    return (len(allc) - rA) - (len(high) - rH), len(allc), nrows


if __name__ == '__main__':
    modp = '--modp' in sys.argv
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    jobs = []
    if args:
        src, dst, k = args[0], args[1], int(args[2])
        Ms = [int(v) for v in args[3:]]
        jobs.append((src, dst, k, Ms))
    else:
        for src, dst in [('S', 'S'), ('S', 'Pe'), ('S', 'Po'), ('Po', 'Pe'), ('S', 'Do'), ('S', 'De'), ('Po', 'Po'), ('Pe', 'Pe')]:
            for k in (0, 1):
                jobs.append((src, dst, k, [2 * k + 1, 2 * k + 2, 2 * k + 3, 2 * k + 4]))
    print("base point (x, y, z) =", BASE, "; arithmetic:", "mod p = 2^61 - 1" if modp else "exact over Q")
    for src, dst, k, Ms in jobs:
        m = 2 * k
        res = []
        for M in Ms:
            d, nc, nr = proj_dim(src, dst, k, M, m, modp)
            res.append("M=%d: %d (%dx%d)" % (M, d, nr, nc))
            print("  %-3s -> %-3s  k = %d  projection on %d-jets:  %s" % (src, dst, k, m, res[-1]), flush=True)
