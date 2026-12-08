"""Lemma F (free transport), tested with no structure assumed, d = 3 and d = 4.
Unknown a(q,p) = sum over reduced p-monomials (p_1-exponent <= 1, total p-degree <= J) of power series in q,
truncated at q-degree Dq.  Equations: all q-coefficients of degree <= Dq-1 of  D a  mod (T-E), D = p.d_q
(these are exact: they involve only unknowns of q-degree <= Dq).
Lemma F <=> every formal solution is a polynomial.  Test: the image of the truncated kernel in the jets of
q-degree <= m,   dim = nullity(M) - nullity(M restricted to columns of q-degree > m),
equals the number of polynomial invariants for every m >= (max degree), i.e. nothing new appears in degrees
> 2J (resp. J for E != 0) once Dq - m is large enough.  Exact ranks over Q (flint)."""
import itertools, sys
from flint import fmpq_mat, fmpq
def monos(d, n): return [m for m in itertools.product(range(n+1), repeat=d) if sum(m) == n]
def run(d, J, E, Dq, ms):
    PB = [m for n in range(J+2) for m in monos(d, n) if m[0] <= 1]          # reduced p-monomials, degree <= J+1
    PU = [m for m in PB if sum(m) <= J]
    QU = [m for n in range(Dq+1) for m in monos(d, n)]
    QE = [m for m in QU if sum(m) <= Dq-1]
    col = {k: i for i, k in enumerate(itertools.product(PU, QU))}
    row = {k: i for i, k in enumerate(itertools.product(PB, QE))}
    def red(m, c, out):                # p_1^2 -> 2E - p_2^2 - ...
        if m[0] >= 2:
            mm = list(m); mm[0] -= 2
            if E: red(tuple(mm), c*2*E, out)
            for i in range(1, d):
                m2 = list(mm); m2[i] += 2; red(tuple(m2), -c, out)
        else: out[m] = out.get(m, 0) + c
    ent = {}
    for (pm, qm), c in col.items():
        for i in range(d):
            if qm[i] == 0: continue
            qq = list(qm); qq[i] -= 1; pp = list(pm); pp[i] += 1
            out = {}; red(tuple(pp), qm[i], out)
            for m2, cf in out.items():
                k = (row[(m2, tuple(qq))], c); ent[k] = ent.get(k, 0) + cf
    def nullity(cols):
        cm = {c: i for i, c in enumerate(cols)}
        A = fmpq_mat(len(row), len(cols))
        for (r, c), v in ent.items():
            if c in cm: A[r, cm[c]] = fmpq(v)
        return len(cols) - A.rank()
    allc = list(range(len(col))); full = nullity(allc); res = []
    for m in ms:
        hi = [c for (pm, qm), c in col.items() if sum(qm) > m]
        res.append((m, full - nullity(hi)))
    print(f" d={d} J={J} E={E} Dq={Dq} ({len(row)}x{len(col)}): truncated kernel {full}; image in jets of degree <= m:",
          ", ".join(f"m={m}: {v}" for m, v in res)); sys.stdout.flush()
print("expected polynomial invariants, d=3: E!=0: J=1: 7, J=2: 26, J=3: 26+ (see AUDIT);  E=0 (conformal Killing, reduced): J=1: 11, J=2: 46")
for Dq in (6, 8, 10):
    run(3, 2, 1, Dq, [2, 3, 4, 5, 6][: (Dq-3)])
for Dq in (6, 8, 10):
    run(3, 2, 0, Dq, [2, 4, 5, 6][: (Dq-4)])
run(3, 1, 1, 7, [1, 2, 3, 4]); run(3, 1, 0, 7, [1, 2, 3, 4])
run(3, 3, 1, 9, [3, 4, 5]); run(3, 3, 0, 10, [6, 7])
run(4, 1, 1, 6, [1, 2, 3]); run(4, 2, 1, 7, [2, 3, 4])
