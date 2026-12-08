"""Finite-type lemma behind itw_cert.py (own code, exact over Q).

Top symbol sigma(y, xi) of a reduced intertwiner of order n: matrix of forms of degree n in xi, and the order n+1
part of H_B D = R H_A reads  g(xi, d_y) sigma + (terms without derivatives of sigma) = 0  mod g(xi, xi).
At the base point g is a nondegenerate quadratic form; over C it is xi1^2 + xi2^2 + xi3^2.  Claim checked:
    A(y, xi), homogeneous of degree 2n+1 in y and n in xi, with xi.d_y A in (xi.xi)  =>  A in (xi.xi).
Then (differentiating) the same holds in every degree >= 2n+1: the Taylor coefficients of sigma of degree > 2n are
determined by the lower ones, so an analytic sigma with vanishing 2n-jet is zero; descend in n.
Method: A ranges over a complement of the ideal (harmonic-free basis: xi1-degree <= 1), image reduced the same way.
"""
import itertools
from flint import fmpq_mat


def homog(k):
    return [m for m in itertools.product(range(k + 1), repeat=3) if sum(m) == k]


def reduce_(m):
    """xi^m modulo xi1^2 + xi2^2 + xi3^2, as {monomial with xi1-degree <= 1: coefficient}"""
    if m[0] < 2:
        return {m: 1}
    out = {}
    for j in (1, 2):
        mm = list(m)
        mm[0] -= 2
        mm[j] += 2
        for k, c in reduce_(tuple(mm)).items():
            out[k] = out.get(k, 0) - c
    return out


for n in range(0, 5):
    d = 2 * n + 1
    cols = [(a, y) for a in homog(n) if a[0] <= 1 for y in homog(d)]
    rows = {(b, y): i for i, (b, y) in enumerate((b, y) for b in homog(n + 1) if b[0] <= 1 for y in homog(d - 1))}
    M = fmpq_mat(len(rows), len(cols))
    for c, (a, y) in enumerate(cols):
        for j in range(3):
            if y[j]:
                yy = list(y)
                yy[j] -= 1
                aa = list(a)
                aa[j] += 1
                for b, cf in reduce_(tuple(aa)).items():
                    M[rows[(b, tuple(yy))], c] += y[j] * cf
    r = M.rank()
    print(f"n={n}: y-degree {d}: {M.nrows()} x {M.ncols()}, rank over Q {r}, kernel {len(cols) - r}"
          f"  {'injective' if r == len(cols) else 'NOT injective'}")
    # control: one degree lower the map must have a kernel (conformal Killing tensors of degree 2n exist)
    d0 = 2 * n
    if d0 > 0:
        cols0 = [(a, y) for a in homog(n) if a[0] <= 1 for y in homog(d0)]
        rows0 = {(b, y): i for i, (b, y) in enumerate((b, y) for b in homog(n + 1) if b[0] <= 1 for y in homog(d0 - 1))}
        M0 = fmpq_mat(len(rows0), len(cols0))
        for c, (a, y) in enumerate(cols0):
            for j in range(3):
                if y[j]:
                    yy = list(y)
                    yy[j] -= 1
                    aa = list(a)
                    aa[j] += 1
                    for b, cf in reduce_(tuple(aa)).items():
                        M0[rows0[(b, tuple(yy))], c] += y[j] * cf
        print(f"      control y-degree {d0}: kernel {len(cols0) - M0.rank()} (> 0 expected)")
