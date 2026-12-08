"""Theorem 3 step 3 in the quotient calculus (README section 5): closed forms and a ball certificate.

On C = {L = 0} (plane z = 0), Psi := an arbitrary constant symmetric 2x2 tensor (Psi(a, b) = Hess_S F(n x a, n x b),
constant on a planar orbit), P = p1^p2, N = q1^q2 (wedge = z-component of the cross product):
   Delta_q F(nhat(q)) = [Psi(q1,q1) + Psi(q2,q2)]/N^2                       (source of the degree -2 equation)
   kappa = -(i/(2 N P)) [Psi(p1,q1) + Psi(p2,q2)],            D kappa = (i/2) Delta_q F                      (a)
   k1    =  (i/(2 P^2)) Psi(p2,p2) B1/(|l1|^2 r1),            D k1  = {kappa, V1}                            (b)
   k12   = -(i/(2 P^2)) Psi(p1+p2,p1+p2) B12/(|q x v|^2 r12), D k12 = {kappa, V12}                           (b)
   M_Psi = {k1, V12} + {k12, V1}        (the r1-odd, r12-odd source of the degree -4 equation), V1 = -1/r1, V12 = 1/r12.
(a), (b): exact expressions evaluated at rational points of C, 40 digits (0 means < 1e-30); they are identities on
all of C (no shell condition), with brackets taken along C (the p-derivatives used are tangent to C).
(c): python-flint balls: the 3x3 matrix of periods oint_c M_Psi dt, Psi in {e_xx, e_xy + e_yx, e_yy}, over three
planar orbits with the same p, has a determinant whose enclosure excludes 0; for E != 0 and for a null p.
Hence oint_c M_Psi dt = 0 on all orbits forces Psi = 0.  No Hessian formula and no reduction rule is used.
Run: ~/.venvs/sao/bin/python sector_quotient.py -> out_sector_quotient.txt
"""
import random
import sympy as sp
from flint import acb, acb_mat, fmpq
from periods import Q1, Q2, P1, P2, QS, PS, R1, R12, ARGS, dq, qrel, vrel, l1sq, msq
from certify import period, plain, leaf, show, dot

out = open("out_sector_quotient.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.write(s + "\n")
    out.flush()


pxx, pxy, pyy = sp.symbols("Psi_xx Psi_xy Psi_yy")


def Psi(a, b):
    return pxx * a[0] * b[0] + pxy * (a[0] * b[1] + a[1] * b[0]) + pyy * a[1] * b[1]


wedge = lambda a, b: a[0] * b[1] - a[1] * b[0]
P = wedge(P1, P2)
N = wedge(Q1, Q2)
lapF = (Psi(Q1, Q1) + Psi(Q2, Q2)) / N**2
kappa = -sp.I / (2 * N * P) * (Psi(P1, Q1) + Psi(P2, Q2))
k1 = sp.I / (2 * P**2) * Psi(P2, P2) * Q1.dot(P1) / (l1sq * R1)
ps = P1 + P2
k12 = -sp.I / (2 * P**2) * Psi(ps, ps) * qrel.dot(vrel) / (msq * R12)
D = lambda e: sum(PS[i] * dq(e, i) for i in range(6))
brV1 = lambda e: sum(sp.diff(e, P1[i]) * Q1[i] for i in range(3)) / R1**3  # {e, -1/r1}
brV12 = lambda e: -sum((sp.diff(e, P1[i]) - sp.diff(e, P2[i])) * qrel[i] for i in range(3)) / R12**3  # {e, 1/r12}
resid = {"(a) D kappa - (i/2) Delta F": D(kappa) - sp.I / 2 * lapF,
         "(b) D k1 - {kappa, V1}": D(k1) - brV1(kappa),
         "(b) D k12 - {kappa, V12}": D(k12) - brV12(kappa)}
M = brV12(k1) + brV1(k12)

random.seed(8)
say("== (a), (b): identities on C, exact rational points, 40 digits ==")
for name, e in resid.items():
    worst = 0
    for _ in range(4):
        rq = lambda: sp.Rational(random.randint(-30, 30), random.randint(7, 13))
        p1, p2 = [rq(), rq(), 0], [rq(), rq(), 0]
        al, be, ga = rq(), rq(), rq()
        q1 = [al * p1[i] + ga * p2[i] for i in range(3)]
        q2 = [ga * p1[i] + be * p2[i] for i in range(3)]
        v = dict(zip(QS + PS, q1 + q2 + p1 + p2))
        v.update({pxx: rq(), pxy: rq(), pyy: rq()})
        r1v = sp.sqrt(sum(x * x for x in q1))
        r12v = sp.sqrt(sum((x - y) ** 2 for x, y in zip(q1, q2)))
        val = abs(complex(sp.N(e.subs(v).subs({R1: r1v, R12: r12v}), 40)))
        worst = max(worst, val)
    say(f"  {name}: {0 if worst < 1e-30 else worst}")

say("\n== (c): ball certificate, det of the 3x3 period matrix of M_Psi ==")
basis = [{pxx: 1, pxy: 0, pyy: 0}, {pxx: 0, pxy: 1, pyy: 0}, {pxx: 0, pxy: 0, pyy: 1}]
funcs = [plain(M.subs(b)) for b in basis]
Q = fmpq
cases = {"E != 0": [acb(Q(1)), acb(Q(1, 2)), acb(0), acb(Q(-2, 3)), acb(Q(3, 4)), acb(0)],
         "E = 0 (null p)": [acb(1), acb(0), acb(0), acb(0, Q(5, 3)), acb(Q(4, 3)), acb(0)]}
params = [(Q(1, 2), Q(-1, 3), Q(1, 5)), (Q(-1, 4), Q(2, 3), Q(1, 6)), (Q(2, 5), Q(1, 7), Q(-1, 3))]
zero = [acb(0)] * 6
for name, p in cases.items():
    rows = []
    for al, be, ga in params:
        q = leaf(zero, p, acb(al, Q(1, 3)), acb(be), acb(ga, Q(1, 4)))
        rows.append(period(funcs, q, p))
    det = acb_mat(rows).det()
    say(f"  [{name}] 2T = {show(dot(p, p))};  det = {show(det)};  contains 0: {det.contains(0)}")
out.close()
