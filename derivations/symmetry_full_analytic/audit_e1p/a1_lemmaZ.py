"""Lemma Z: pi(f^k e^k) acts on V_j by tr(f^k e^k|V_j)/dim V_j.
Claim: = (k!)^2/(2k+1)! * prod_{s=1..k} (4C+1-s^2), C=j(j+1); positive for 2j>=k, zero for 2j<k.
Exact rationals; e,f built from scratch on the weight basis (no sympy.physics)."""
from fractions import Fraction as Fr
from math import factorial
def ef(twoj):
    n = twoj + 1; j = Fr(twoj, 2)
    # basis m = j, j-1, ..., -j ; f v_i = v_{i+1}, e v_i = i(2j-i+1) v_{i-1}  (standard sl2 module)
    e = [[Fr(0)]*n for _ in range(n)]; f = [[Fr(0)]*n for _ in range(n)]
    for i in range(1, n): e[i-1][i] = Fr(i*(twoj - i + 1)); f[i][i-1] = Fr(1)
    return e, f
def mul(A, B):
    n = len(A); return [[sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
def mpow(A, k):
    n = len(A); R = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for _ in range(k): R = mul(R, A)
    return R
ok = True
# sanity of the module: [e,f]=h, Casimir C = (ef+fe)/2 + h^2/4 = j(j+1)
for twoj in range(0, 9):
    e, f = ef(twoj); n = twoj+1
    E, F = mul(e, f), mul(f, e)
    for i in range(n):
        h = E[i][i] - F[i][i]
        assert h == twoj - 2*i
        assert (E[i][i] + F[i][i])/2 + h*h/4 == Fr(twoj*(twoj+2), 4)
for k in range(0, 8):
    row = []
    for twoj in range(0, 15):
        e, f = ef(twoj); n = twoj + 1
        M = mul(mpow(f, k), mpow(e, k))
        mean = sum(M[i][i] for i in range(n))/n
        C4p1 = (twoj + 1)**2            # 4C+1
        form = Fr(factorial(k)**2, factorial(2*k+1))
        for s in range(1, k+1): form *= (C4p1 - s*s)
        good = (mean == form) and ((mean > 0) == (twoj >= k)) and (mean >= 0)
        ok &= good; row.append(str(mean))
    print(f"k={k}: means over 2j=0..14: {' '.join(row)}")
print("formula matches for k<=7, 2j<=14 (more than k+1 values of j, so equality in C[C]):", ok)
