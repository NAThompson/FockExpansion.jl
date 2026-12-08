"""Degree bound for conformal Killing tensors of flat R^6, by exact linear algebra over Q.

Port of ../symmetry_all_orders/ckt_degree_bound.py to d = 6.  A rank-n conformal Killing tensor is a
polynomial K(x, xi), homogeneous of degree n in xi, defined modulo |xi|^2, with
xi . grad_x K = 0 mod |xi|^2.  Representatives: degree <= 1 in xi_1.

The equation has constant coefficients and is homogeneous in x, so homogeneous components and
x-derivatives of solutions are solutions: if no nonzero solution is homogeneous of degree 2n+1, every
formal (hence analytic) solution is a polynomial of degree <= 2n and vanishes if its 2n-jet at one
point vanishes.

The system splits into 64 blocks by the parities of (xi-exponent + x-exponent) in each of the six
coordinates (xi_i d/dx_i and xi_1^2 -> -xi_2^2 - ... - xi_6^2 preserve them); each block rank is
computed exactly over Q (flint fmpz_mat).

Output: for n = 1..NMAX the number of solutions homogeneous of degree k = 0..2n+1 and the total, to
be compared with the dimension of the n-th Cartan power of so(7,1): 28, 300, 1925 (Weyl formula for
the so(8) weight n*omega_2).

usage: python ckt_degree_bound_r6.py [NMAX=3]
"""
import sys
import itertools
from fractions import Fraction
from flint import fmpz_mat

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3
DIM = 6


def weyl_dim_so8_cartan(n):
    """dimension of the so(8) irrep with highest weight n*omega_2 = (n, n, 0, 0)."""
    lam = [n, n, 0, 0]
    rho = [3, 2, 1, 0]
    num = den = Fraction(1)
    for i in range(4):
        for j in range(i + 1, 4):
            li, lj = lam[i] + rho[i], lam[j] + rho[j]
            num *= (li - lj) * (li + lj)
            den *= (rho[i] - rho[j]) * (rho[i] + rho[j])
    return int(num / den)


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for i in range(total + 1):
        for rest in compositions(total - i, parts - 1):
            yield (i,) + rest


def reduced(n):
    return [e for e in compositions(n, DIM) if e[0] <= 1]


def reduce_mono(e):
    out = {e: 1}
    while any(k[0] >= 2 for k in out):
        new = {}
        for k, c in out.items():
            if k[0] >= 2:
                for t in range(1, DIM):
                    kk = list(k)
                    kk[0] -= 2
                    kk[t] += 2
                    kk = tuple(kk)
                    new[kk] = new.get(kk, 0) - c
            else:
                new[k] = new.get(k, 0) + c
        out = new
    return out


for n in range(1, NMAX + 1):
    A = reduced(n)
    dims = []
    for k in range(0, 2 * n + 2):
        mons = list(compositions(k, DIM))
        if k == 0:
            dims.append(len(A))
            continue
        blocks = {}
        for a in A:
            for m in mons:
                par = tuple((a[t] + m[t]) % 2 for t in range(DIM))
                col = {}
                for i in range(DIM):
                    if m[i] == 0:
                        continue
                    mm = tuple(m[t] - (t == i) for t in range(DIM))
                    e = tuple(a[t] + (t == i) for t in range(DIM))
                    for b, c in reduce_mono(e).items():
                        col[(b, mm)] = col.get((b, mm), 0) + c * m[i]
                blocks.setdefault(par, []).append(col)
        nsol = 0
        for par, cols in blocks.items():
            rows = {}
            for col in cols:
                for r in col:
                    rows.setdefault(r, len(rows))
            M = fmpz_mat(max(len(rows), 1), len(cols))
            for j, col in enumerate(cols):
                for r, v in col.items():
                    M[rows[r], j] = v
            nsol += len(cols) - M.rank()
        dims.append(nsol)
    want = weyl_dim_so8_cartan(n)
    print(f"d=6 rank n={n}: solutions homogeneous of degree k=0..{2*n+1}: {dims}   total {sum(dims)}"
          f"  (Cartan power of so(7,1): {want})   degree 2n+1: {dims[-1]}")
    sys.stdout.flush()
    assert dims[-1] == 0 and sum(dims) == want
