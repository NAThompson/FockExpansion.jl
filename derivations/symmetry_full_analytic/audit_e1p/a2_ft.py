"""Lemma FT_d. (i) P(k): R_n -> R_{n+1}, sigma -> (xi.k) sigma mod |xi|^2 has full column rank for k != 0,
isotropic k included.  (ii) minimal N: polynomial solutions of xi.grad sigma = 0 mod |xi|^2, homogeneous of
x-degree M: nonzero at M = 2n, zero at M = 2n+1.
Rank mod p is a lower bound for the rank over Z[i] (resp. Q), so 'full column rank mod p' is rigorous."""
import itertools, random, sys
from flint import nmod_mat, fmpq_mat, fmpq
def monos(d, n):
    return [m for m in itertools.product(range(n+1), repeat=d) if sum(m) == n]
def basis(d, n):          # reduced: xi_1-exponent <= 1
    return [m for m in monos(d, n) if m[0] <= 1]
def reduce_(poly, d):     # poly: dict mono->coef ; xi_1^2 -> -(xi_2^2+...+xi_d^2)
    out = {}
    stack = list(poly.items())
    while stack:
        m, c = stack.pop()
        if c == 0: continue
        if m[0] >= 2:
            for i in range(1, d):
                mm = list(m); mm[0] -= 2; mm[i] += 2
                stack.append((tuple(mm), -c))
        else:
            out[m] = out.get(m, 0) + c
    return out
def Pk(d, n, k, p):
    B0, B1 = basis(d, n), basis(d, n+1); idx = {m: i for i, m in enumerate(B1)}
    M = [[0]*len(B0) for _ in B1]
    for j, m in enumerate(B0):
        poly = {}
        for i in range(d):
            mm = list(m); mm[i] += 1; poly[tuple(mm)] = k[i] % p
        for mm, c in reduce_(poly, d).items(): M[idx[mm]][j] = (M[idx[mm]][j] + c) % p
    return nmod_mat(M, p)
p = 65521                        # = 1 mod 4
i_ = next(a for a in range(2, p) if a*a % p == p-1)
random.seed(7)
print("(i) injectivity of P(k)")
for d, n in [(3,0),(3,1),(3,2),(3,3),(3,4),(4,2),(6,0),(6,1),(6,2),(6,3)]:
    h = len(basis(d, n)); res = []
    ks = {"generic": [random.randrange(1, 50) for _ in range(d)],
          "isotropic (1,i,0..)": [1, i_] + [0]*(d-2),
          "isotropic (3,4,5i,0..)": [3, 4, 5*i_] + [0]*(d-3)}
    if d >= 6: ks["isotropic (1,i,2,2i,3,3i)"] = [1, i_, 2, 2*i_, 3, 3*i_]
    for name, k in ks.items():
        if name != "generic": assert sum(x*x for x in k) % p == 0
        res.append((name, Pk(d, n, k, p).rank()))
    print(f" d={d} n={n} dim R_n={h} dim R_n+1={len(basis(d,n+1))}:", "; ".join(f"{a}: rank {r}" for a, r in res),
          "OK" if all(r == h for _, r in res) else "FAIL")
# exhaustive over a small field: every nonzero k in F_13^3 (13 = 1 mod 4 so isotropic vectors exist)
q = 13; bad = 0; niso = 0
for k in itertools.product(range(q), repeat=3):
    if not any(k): continue
    niso += (sum(x*x for x in k) % q == 0)
    for n in (1, 2, 3):
        bad += Pk(3, n, k, q).rank() != len(basis(3, n))
print(f" exhaustive F_13^3 minus 0 (of which {niso} isotropic), n=1,2,3: rank-deficient cases = {bad}")
print("(ii) homogeneous polynomial solutions of x-degree M (nullity)")
def nullity(d, n, M, exact):
    B0, B1 = basis(d, n), basis(d, n+1); X0, X1 = monos(d, M), monos(d, M-1)
    col = {(b, x): i for i, (b, x) in enumerate(itertools.product(B0, X0))}
    row = {(b, x): i for i, (b, x) in enumerate(itertools.product(B1, X1))}
    ent = {}
    for (b, x), c in col.items():
        for i in range(d):
            if x[i] == 0: continue
            xx = list(x); xx[i] -= 1; bb = list(b); bb[i] += 1
            for mm, cf in reduce_({tuple(bb): x[i]}, d).items():
                key = (row[(mm, tuple(xx))], c); ent[key] = ent.get(key, 0) + cf
    if exact:
        A = fmpq_mat(len(row), len(col))
        for (r, c), v in ent.items(): A[r, c] = fmpq(v)
    else:
        A = nmod_mat(len(row), len(col), p)
        for (r, c), v in ent.items(): A[r, c] = v % p
    return len(col) - A.rank(), len(row), len(col)
for d, n, exact in [(3,1,True),(3,2,True),(3,3,True),(4,1,True),(4,2,True),(6,1,True),(6,2,False)]:
    out = []
    for M in (2*n, 2*n+1, 2*n+2):
        if d == 6 and n == 2 and M > 2*n+1: continue
        nl, r, c = nullity(d, n, M, exact); out.append(f"M={M}: {nl} ({r}x{c})")
    print(f" d={d} n={n} [{'Q' if exact else 'mod p: nullity is an upper bound'}]:", "; ".join(out)); sys.stdout.flush()
