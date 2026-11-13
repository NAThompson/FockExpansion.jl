"""Degree bound for conformal Killing tensors of flat R^3, by exact linear algebra (README 6).

A rank-n conformal Killing tensor is a polynomial K(x, xi), homogeneous of degree n in xi and
defined modulo |xi|^2, with  xi . grad_x K = 0  mod |xi|^2.  Representatives: degree <= 1 in
xi_1 (a complement of the ideal (|xi|^2), like the harmonic polynomials; the two are related
by a constant invertible map, so jets correspond).

The equation has constant coefficients and is homogeneous in x.  Hence the homogeneous
components (about any point) of a formal solution are solutions, and x-derivatives of solutions
are solutions.  So if there is no nonzero solution homogeneous of degree 2n+1 in x, there is
none of any degree > 2n: every (formal, hence every analytic) rank-n conformal Killing tensor
is a polynomial of degree <= 2n, and it vanishes if its 2n-jet at one point vanishes.

Output: for n = 1..NMAX the number of solutions homogeneous of degree k = 0..2n+1 (exact rank
over Q), and the total, which must be C(2n+3, 3) = dim of the Cartan power of so(4,1).

usage: python ckt_degree_bound.py [NMAX=6]
"""
import sys
import itertools
from math import comb
from flint import fmpq_mat

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6


def reduced(n):
    """exponents (e1, e2, e3) of xi with e1 <= 1 and total n."""
    return [(e1, e2, n - e1 - e2) for e1 in (0, 1) for e2 in range(n - e1 + 1)]


def reduce_mono(e):
    """xi^e modulo |xi|^2 as {reduced exponent: coeff}, using xi1^2 = -xi2^2 - xi3^2."""
    out = {e: 1}
    while any(k[0] >= 2 for k in out):
        new = {}
        for k, c in out.items():
            if k[0] >= 2:
                for t in ((k[0] - 2, k[1] + 2, k[2]), (k[0] - 2, k[1], k[2] + 2)):
                    new[t] = new.get(t, 0) - c
            else:
                new[k] = new.get(k, 0) + c
        out = new
    return out


for n in range(1, NMAX + 1):
    A, B = reduced(n), reduced(n + 1)
    dims = []
    for k in range(0, 2 * n + 2):
        mons = [m for m in itertools.product(range(k + 1), repeat=3) if sum(m) == k]
        low = [m for m in itertools.product(range(k), repeat=3) if sum(m) == k - 1]
        cols = [(a, m) for a in A for m in mons]
        if k == 0:
            dims.append(len(cols))
            continue
        rows = {(b, m): i for i, (b, m) in enumerate((b, m) for b in B for m in low)}
        M = [[0] * len(cols) for _ in rows]
        for j, (a, m) in enumerate(cols):
            for i in range(3):  # xi_i d/dx_i
                if m[i] == 0:
                    continue
                mm = tuple(m[t] - (t == i) for t in range(3))
                e = tuple(a[t] + (t == i) for t in range(3))
                for b, c in reduce_mono(e).items():
                    M[rows[(b, mm)]][j] += c * m[i]
        dims.append(len(cols) - fmpq_mat(M).rank())
    print(f"rank n={n}: solutions homogeneous of degree k=0..{2*n+1}: {dims}   total {sum(dims)}"
          f"  (C(2n+3,3) = {comb(2*n+3, 3)})   degree 2n+1: {dims[-1]}")
    assert dims[-1] == 0 and sum(dims) == comb(2 * n + 3, 3)
