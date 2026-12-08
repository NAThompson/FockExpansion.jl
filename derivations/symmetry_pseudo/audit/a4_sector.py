"""Audit of Theorem 3 (S sector, C = {L = 0}), end to end in the q-representative, for an ARBITRARY
symmetric tensor Phi = intrinsic Hessian of F at nhat (3 free components), without the reduction rule:
  s = F(nhat(q)) + kappa + (k_1 + k_12 + ...) + ...,
  (0) Lap_q F(nhat(q)) = [Phi(q1 x n, q1 x n) + Phi(q2 x n, q2 x n)] / N^2                (3D, symbolic derivative)
  (1) D kappa = (i/2) Lap_q F(nhat(q))            on C  (the hbar^1 equation; the potential does not occur)
  (2) D k_j   = {kappa, V_j}                      on C  (j = 1, 12)
  (3) oint_c ({k_1, V_12} + {k_12, V_1}) dt  =  (i/(2 P^2)) sum_jk H_jk Phi(eps_j, eps_k),
      H_jk = d^2 I_c / dq_{j,n} dq_{k,n} obtained from MY direct kick functional (a2), by central differences
      of the normal kick components under normal displacements (30-digit arithmetic, h = 1e-9).
Plane z = 0, n = e_z, Z1 = lam = 1.   Run: ~/.venvs/sao/bin/python a4_sector.py > out_a4_sector.txt
"""
import sys, random
import sympy as sp
import mpmath as mp
from core import *

mp.mp.dps = 30
random.seed(11)
Q = lambda a, b=1: mp.mpf(a) / b
C = lambda a, b, c=0, d=1: mp.mpc(Q(a, b), Q(c, d))

print("== 0. Laplacian of F(nhat(q)) on R^6 against the intrinsic Hessian (generic 3D points) ==")
n1, n2, n3 = sp.symbols("n1 n2 n3")
nn = sp.Matrix([n1, n2, n3])
cr = q1.cross(q2)
N2 = cr.dot(cr)
nhat = cr / sp.sqrt(N2)
for name, Ft in {"n_x n_y": n1 * n2, "n_z": n3, "n_x^3 + n_y n_z": n1**3 + n2 * n3, "1/(2 + n_x n_z)": 1 / (2 + n1 * n3)}.items():
    F = Ft.subs(dict(zip(nn, nhat)))
    lap = sum(sp.diff(F, x, 2) for x in QS)
    grad = sp.Matrix([sp.diff(Ft, x) for x in nn])
    hess = sp.hessian(Ft, list(nn))
    def Phi(u, v):
        return (u.T * hess * v)[0] - grad.dot(nn) * u.dot(v)
    pred = ((Phi(q1.cross(nn), q1.cross(nn)) + Phi(q2.cross(nn), q2.cross(nn))) / N2).subs(dict(zip(nn, nhat)), simultaneous=True)
    f = sp.lambdify(QS, [lap, pred], "mpmath")
    m = 0
    for _ in range(3):
        pt = [mp.mpc(random.randint(-20, 20), random.randint(-20, 20)) / random.randint(5, 11) for _ in range(6)]
        a, b = f(*pt)
        m = max(m, abs(a - b) / abs(a))
    print(f"  F = {name:18s} max rel. |Lap_q F - formula| = {mp.nstr(m, 3)}")

# ---------- planar chain ----------
A, B = nuc1(-1), ee(1)
terms = [A, B]
f11, f12, f22 = sp.symbols("f11 f12 f22")
PH = [f11, f12, f22]
def Phi2(u, v):
    return f11 * u[0] * v[0] + f12 * (u[0] * v[1] + u[1] * v[0]) + f22 * u[1] * v[1]
J = lambda x: sp.Matrix([-x[1], x[0], 0])        # e_z x (in-plane vector)
P = p1[0] * p2[1] - p1[1] * p2[0]
N = q1[0] * q2[1] - q1[1] * q2[0]
e1, e2 = J(p2), -J(p1)
kappa = sp.I / (2 * N * P) * (-Phi2(e1, J(q2)) + Phi2(e2, J(q1)))
l1z = q1[0] * p1[1] - q1[1] * p1[0]
qr, v = q1 - q2, p1 - p2
mz = qr[0] * v[1] - qr[1] * v[0]
B1 = q1[0] * p1[0] + q1[1] * p1[1]
B12 = qr[0] * v[0] + qr[1] * v[1]
k1 = sp.I / (2 * P**2) * Phi2(e1, e1) * B1 / (l1z**2 * A.R)
k12 = -sp.I / (2 * P**2) * Phi2(e1 - e2, e1 - e2) * B12 / (mz**2 * B.R)
free_src = sp.I / (2 * N**2) * (Phi2(J(q1), J(q1)) + Phi2(J(q2), J(q2)))
res0 = Dflow(kappa, terms) - free_src
res1 = Dflow(k1, terms) - br(kappa, A.V, terms)
res12 = Dflow(k12, terms) - br(kappa, B.V, terms)
Smix = mixed_source(k1, k12, A, B, terms)
comps = lambda e: [sp.diff(e, x) for x in PH]
F_res = lamb(comps(res0) + comps(res1) + comps(res12), terms)
F_mix = lamb(comps(Smix), terms)
F_aux = sp.lambdify(XS, [P] + [sp.diff(Phi2(a, b), x) for (a, b) in [(e1, e1), (e1, e2), (e2, e2)] for x in PH], "mpmath")

# my direct helium kick functional (as in a2)
UW = list(sp.symbols("u1 u2 u3 w1 w2 w3"))
fl = sum(UW[i] * PS[i] for i in range(6))
sA, _ = first_order(fl, A, terms)
sB, _ = first_order(fl, B, terms)
Sk = mixed_source(sA, sB, A, B, terms)
F_kick = lamb([sp.diff(Sk, x) for x in UW], terms)
print("built", file=sys.stderr)


def planar_leaf(p, al, be, ga):
    return leaf([mp.mpc(0)] * 6, p, al, be, ga)


def hessian(q, p, h=mp.mpf(10) ** -9):
    H = {}
    n = int(max(400, mp.ceil(80 / ellipse_mu(A, B, q, p))))
    for k, idx in ((1, 2), (2, 5)):
        qp_, qm_ = list(q), list(q)
        qp_[idx] += h; qm_[idx] -= h
        Kp, _ = period(F_kick, A, B, qp_, p, n=n)
        Km, _ = period(F_kick, A, B, qm_, p, n=n)
        for j, jdx in ((1, 2), (2, 5)):
            H[j, k] = (Kp[jdx] - Km[jdx]) / (2 * h)
    return H


def run(label, p, params):
    print(f"\n== planar sample [{label}]: p1 = ({mp.nstr(p[0],4)}, {mp.nstr(p[1],4)}), p2 = ({mp.nstr(p[3],4)}, {mp.nstr(p[4],4)}), 2T = {mp.nstr(vdot(p, p), 5)} ==")
    Ks, Hs = [], []
    for al, be, ga in params:
        q = planar_leaf(p, al, be, ga)
        mu = ellipse_mu(A, B, q, p)
        # residuals of the transport equations at the base point (R's principal)
        RA = mp.sqrt(vdot(q[:3], q[:3])); SA = mp.sqrt(vdot(p[:3], p[:3]))
        d = [q[i] - q[3 + i] for i in range(3)]; vv = [p[i] - p[3 + i] for i in range(3)]
        RB = mp.sqrt(vdot(d, d)); SB = mp.sqrt(vdot(vv, vv))
        r = F_res(*q, *p, RA, SA, RB, SB)
        K, _ = period(F_kick, A, B, q, p)
        Pi, _ = period(F_mix, A, B, q, p)
        H = hessian(q, p)
        aux = F_aux(*q, *p)
        Pn = aux[0]
        pred = [1j / (2 * Pn**2) * (H[1, 1] * aux[1 + c] + (H[1, 2] + H[2, 1]) * aux[4 + c] + H[2, 2] * aux[7 + c]) for c in range(3)]
        print(f"  orbit (mu = {mp.nstr(mu, 3)}): |D kappa - (i/2)Lap F| = {mp.nstr(max(abs(x) for x in r[:3]), 2)}, |D k1 - {{kappa,V1}}| = {mp.nstr(max(abs(x) for x in r[3:6]), 2)}, |D k12 - {{kappa,V12}}| = {mp.nstr(max(abs(x) for x in r[6:]), 2)}")
        print(f"     normal kicks |K_1z|, |K_2z| = {mp.nstr(abs(K[2]), 2)}, {mp.nstr(abs(K[5]), 2)};  K.p = {mp.nstr(abs(vdot(K, p)), 2)};  H12 - H21 = {mp.nstr(abs(H[1, 2] - H[2, 1]), 2)}")
        for c, nm in enumerate(["f11", "f12", "f22"]):
            print(f"     Phi component {nm}: period = {mp.nstr(Pi[c], 14)},  (i/2P^2) sum H Phi(eps,eps) = {mp.nstr(pred[c], 14)},  |diff| = {mp.nstr(abs(Pi[c] - pred[c]), 2)}")
        Ks.append([K[0], K[1], K[3], K[4]])
        Hs.append([H[1, 1], H[1, 2], H[2, 2]])
    sv = svals(Ks)
    print("  in-plane kicks (orbits x 4): singular values / largest: " + " ".join(mp.nstr(s / sv[0], 3) for s in sv))
    d = mp.det(mp.matrix(Hs[:3]))
    sc = 1
    for r in Hs[:3]:
        sc *= max(abs(x) for x in r)
    print(f"  det of (H11, H12, H22) over the first three orbits = {mp.nstr(d, 10)}   (det / prod row max = {mp.nstr(abs(d) / sc, 3)})")


cands = [(C(1, 2, 1, 3), Q(-1, 3), C(1, 5, 1, 4)), (C(-1, 4, 1, 3), Q(2, 3), C(1, 6, 1, 4)), (C(2, 5, 1, 3), Q(1, 7), C(-1, 3, 1, 4)),
         (C(3, 7, -1, 5), Q(-2, 5), C(2, 9, 1, 3)), (C(-2, 3, 1, 6), Q(3, 8), C(-1, 7, -2, 5)), (C(1, 3, 2, 5), Q(5, 6), C(3, 8, -1, 2)),
         (C(-3, 4, -1, 2), Q(-4, 7), C(1, 2, 2, 3))]
def pick(p, k):
    out = []
    for c in cands:
        if ellipse_mu(A, B, planar_leaf(p, *c), p) >= Q(8, 100):
            out.append(c)
        if len(out) == k:
            break
    return out

pA = [C(3, 4), C(-2, 5), mp.mpc(0), C(1, 3), C(5, 7), mp.mpc(0)]                      # my own, E != 0
pB = [C(1, 1), C(0, 1), mp.mpc(0), C(0, 1, 5, 3), C(4, 3), mp.mpc(0)]                  # Codex's null point (1,0),(5i/3,4/3): E = 0
pC = [C(2, 1), C(1, 1), mp.mpc(0), mp.mpc(1, 2), mp.mpc(-2, 0) * 0 + mp.mpc(0, 0), mp.mpc(0)]
# my own null point: p1 = (2, 1), p2 = (1 + 2i, c) with c^2 = -5 - (1+2i)^2 = -2 - 4i
c_ = mp.sqrt(mp.mpc(-2, -4))
pC = [C(2, 1), C(1, 1), mp.mpc(0), mp.mpc(1, 2), c_, mp.mpc(0)]
for label, p in (("E != 0 (mine)", pA), ("E = 0 (mine, null p)", pC)):
    run(label, p, pick(p, 4))
