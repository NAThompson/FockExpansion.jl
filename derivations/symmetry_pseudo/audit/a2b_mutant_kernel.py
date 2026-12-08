"""Side check for control (c) of a2: kernel of the mutated functional (s1_12 -> -s1_12), i.e. of K_a - K_b
where K_a = oint {s1_1, V12}, K_b = oint {s1_12, V1} (helium: K = K_a + K_b, kernel = p).
Run: ~/.venvs/sao/bin/python a2b_mutant_kernel.py > out_a2b_mutant_kernel.txt"""
import sympy as sp, mpmath as mp
from core import *
mp.mp.dps = 30
Q = lambda a, b=1: mp.mpf(a) / b
C = lambda a, b, c=0, d=1: mp.mpc(Q(a, b), Q(c, d))
UW = list(sp.symbols("u1 u2 u3 w1 w2 w3"))
A, B = nuc1(-1), ee(1)
terms = [A, B]
f = sum(UW[i] * PS[i] for i in range(6))
sA, _ = first_order(f, A, terms)
sB, _ = first_order(f, B, terms)
Sa = sum(td(sA, PS[i], terms) * td(B.V, QS[i], terms) for i in range(6))
Sb = sum(td(sB, PS[i], terms) * td(A.V, QS[i], terms) for i in range(6))
F = lamb([sp.diff(Sa, x) for x in UW] + [sp.diff(Sb, x) for x in UW], terms)
p = [C(2, 3), C(-1, 5), C(3, 7), C(1, 4), C(5, 6), C(-2, 9)]
q0 = [C(2, 7, 1, 5), C(-3, 4), C(1, 6, -2, 9), C(5, 8, 1, 3), C(-1, 3, 1, 4), C(4, 9)]
par = [(Q(1, 5), Q(-1, 4), C(1, 6, 1, 5)), (Q(-2, 7), Q(1, 3), C(-1, 8, 1, 4)), (Q(1, 9), Q(3, 7), C(1, 4, -1, 6)),
       (Q(-1, 5), Q(-1, 6), C(2, 7, 1, 3)), (Q(3, 8), Q(1, 7), C(-1, 5, -1, 4)), (Q(-1, 7), Q(2, 9), C(1, 3, 2, 7))]
Ka, Kb = [], []
for x in par:
    r, mu = period(F, A, B, leaf(q0, p, *x), p)
    Ka.append(r[:6]); Kb.append(r[6:])
P1 = p[:3] + [0, 0, 0]; P2 = [0, 0, 0] + p[3:]
for nm, rows in (("K_a", Ka), ("K_b", Kb), ("K_a + K_b (helium)", [[a + b for a, b in zip(x, y)] for x, y in zip(Ka, Kb)]),
                 ("K_a - K_b (mutant)", [[a - b for a, b in zip(x, y)] for x, y in zip(Ka, Kb)])):
    sv = svals(rows)
    print(f"{nm:22s} sing. values/largest: " + " ".join(mp.nstr(s / sv[0], 3) for s in sv)
          + f";  max|K.(p1,0)| = {mp.nstr(max(abs(vdot(r, P1)) for r in rows), 3)}, max|K.(0,p2)| = {mp.nstr(max(abs(vdot(r, P2)) for r in rows), 3)}")
