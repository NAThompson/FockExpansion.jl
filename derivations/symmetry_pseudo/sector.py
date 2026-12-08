"""S sector (constraint surface C = {L = 0}, planar orbits): kicks, anomaly, pole.  README section 5.

1. On C the kicks K = d_q I_v lie in the plane and span the 3 in-plane directions tangent to the shell.
2. Normal-normal Hessian H_jk = d^2 I_v / dq_j,n dq_k,n on planar orbits: spans Sym^2(C^2) as the orbit varies.
   (anomaly of F(pihat) at order hbar Z1 lam:  -(1/pi^2) sum_jk H_jk Hess F(e_j, e_k),  e = (J p2, -J p1).)
3. Anomaly rule, free control: pihat = nhat(q) (1 + kappa) mod (L) with kappa = (i/2) sum_i {b_i, L_i},
   nhat - pihat = sum b_i L_i; must give D kappa = -i rho^2/(2 N^2), i.e. sum_i {b_mi, L_i} = nhat_m (q.p)/(pi N).
4. Class I pole at order hbar Z1: d^2/dq1_n^2 of W1 = -(1/(2 sqrt a)) log((B1 + sqrt a r1)/(B1 - sqrt a r1))
   at a planar point equals B1/(|l1|^2 r1).
Run: ~/.venvs/sao/bin/python sector.py -> out_sector.txt
"""
import sys
import numpy as np
import sympy as sp
from periods import (J, dq, lam, integrate, kick, leaf_point, rnd, rank_report, Q1, Q2, P1, P2, QS, PS, ARGS)

ddJ = {(j, k): lam(dq(dq(J, 2 + 3 * j), 2 + 3 * k)) for j, k in [(0, 0), (0, 1), (1, 1)]}


def planar(rng, cplx_q=True):
    p = np.zeros(6, complex)
    p[[0, 1, 3, 4]] = rng.normal(size=4)
    return p


def main(out):
    rng = np.random.default_rng(11)
    print("== 1. kicks on C (plane z = 0): normal components and in-plane rank ==", file=out)
    p = planar(rng)
    Ks, Hs, rows = [], [], []
    for k in range(10):
        al, be, ga = rnd(rng, 3)
        q = leaf_point(np.zeros(6, complex), p, al, be, ga)
        K = kick(q, p)
        Ks.append(K)
        H = integrate([ddJ[0, 0], ddJ[0, 1], ddJ[1, 1]], q, p)
        H2 = integrate([ddJ[0, 0], ddJ[0, 1], ddJ[1, 1]], q + 0.37 * p, p)
        Hs.append(H)
        rows.append((np.linalg.norm(H - H2) / np.linalg.norm(H)))
    Ks, Hs = np.array(Ks), np.array(Hs)
    print(f"  max |K_z| / |K| = {np.max(np.abs(Ks[:, [2, 5]])) / np.max(np.abs(Ks)):.1e}", file=out)
    rank_report(Ks[:, [0, 1, 3, 4]], "10 planar orbits x 4 in-plane components", out)
    print("\n== 2. normal-normal Hessian (H11, H12, H22) of I_v on the same planar orbits ==", file=out)
    print(f"  D-invariance: max rel. change along the orbit = {max(rows):.1e}", file=out)
    rank_report(Hs, "10 orbits x 3", out)
    a, b, c = p[:3] @ p[:3], p[3:] @ p[3:], p[:3] @ p[3:]
    w1 = b * Hs[:, 0] - 2 * c * Hs[:, 1] + a * Hs[:, 2]
    print("  b H11 - 2c H12 + a H22 (anomaly of pihat itself) on the first orbits:", np.array2string(w1[:4], precision=6), file=out)
    print("  control lam -> second nucleus: {W2, V1} = 0 identically (W2 depends on (q2, p2), V1 on q1): I_v = 0.", file=out)

    print("\n== 3. anomaly rule on the free control: sum_i {b_mi, L_i} vs nhat_m (q.p)/(pi N) ==", file=out)
    n_q = Q1.cross(Q2)
    n_q = n_q / sp.sqrt(n_q.dot(n_q))
    pi_p = P1.cross(P2)
    pi_p = pi_p / sp.sqrt(pi_p.dot(pi_p))
    X = QS + PS
    Lv = Q1.cross(P1) + Q2.cross(P2)
    gradL = sp.lambdify(X, sp.Matrix([[sp.diff(Lv[i], x) for x in X] for i in range(3)]), "numpy")
    gradg = sp.lambdify(X, sp.Matrix([[sp.diff(n_q[m] - pi_p[m], x) for x in X] for m in range(3)]), "numpy")

    def btensor(x):
        G = np.array(gradL(*x), float)
        nu = np.linalg.pinv(G)  # 12 x 3, dL(nu_i) = e_i
        return np.array(gradg(*x), float) @ nu  # b[m, i]

    def rot(i, th, x):
        ax = np.zeros(3)
        ax[i] = 1
        Kx = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
        Rm = np.eye(3) + np.sin(th) * Kx + (1 - np.cos(th)) * Kx @ Kx
        return np.concatenate([Rm @ x[3 * k:3 * k + 3] for k in range(4)])

    for trial in range(3):
        # random point of C with nhat = +pihat, in a random plane
        p1, p2 = rng.normal(size=3), rng.normal(size=3)
        while True:
            al, be, ga = rng.normal(size=3)
            q1, q2 = al * p1 + ga * p2, ga * p1 + be * p2
            if np.cross(q1, q2) @ np.cross(p1, p2) > 0:
                break
        x = np.concatenate([q1, q2, p1, p2])
        h = 1e-4
        anom = np.zeros(3)
        for i in range(3):
            anom += (btensor(rot(i, h, x))[:, i] - btensor(rot(i, -h, x))[:, i]) / (2 * h)
        nh = np.cross(q1, q2)
        N = np.linalg.norm(nh)
        nh = nh / N
        pred = nh * (q1 @ p1 + q2 @ p2) / (np.linalg.norm(np.cross(p1, p2)) * N)
        print(f"  trial {trial}: sum_i {{b_mi, L_i}} = {np.array2string(anom, precision=8)}", file=out)
        print(f"            nhat (q.p)/(pi N)  = {np.array2string(pred, precision=8)}   |diff| = {np.linalg.norm(anom - pred):.1e}", file=out)

    print("\n== 4. Class I pole at order hbar Z1 (symbolic) ==", file=out)
    x, y, z, px, py = sp.symbols("x y z p_x p_y", real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    aa = px**2 + py**2
    B = x * px + y * py
    W = -sp.log((B + sp.sqrt(aa) * r) / (B - sp.sqrt(aa) * r)) / (2 * sp.sqrt(aa))
    lhs = sp.diff(W, z, 2).subs(z, 0)
    l2 = (x * py - y * px) ** 2
    rhs = B / (l2 * sp.sqrt(x**2 + y**2))
    print("  d_z^2 W1 |_{z=0} - B1/(|l1|^2 r1) =", sp.simplify(lhs - rhs), file=out)
    print("  D W1 - (-1/r1) =", sp.simplify((px * sp.diff(W, x) + py * sp.diff(W, y) + 1 / r).subs(z, 0)), file=out)


if __name__ == "__main__":
    with open("out_sector.txt", "w") as fh:
        class Tee:
            def write(self, s):
                sys.stdout.write(s)
                fh.write(s)

            def flush(self):
                sys.stdout.flush()
        main(Tee())


def reduced_check(out):
    """5. End-to-end check of the anomaly at order hbar Z1 lam by the reduced transport equations.
    pihat = nhat (1 + kappa + k1_1 + k1_12 + k2 + ...) on S states, kappa = (i/2)(q.p)/(pi.(q1xq2)),
    D k1_j = {kappa, V_j}, D k2_mixed = {k1_1, V12} + {k1_12, V1}. Closed forms on C:
       k1_1 = -(i/2) b B1/(pi^2 |l1|^2 r1),   k1_12 = (i/2) |p1+p2|^2 B12/(pi^2 |q x v|^2 r12).
    Prediction from the R^6 anomaly:  oint_c D k2_mixed dt = -(i/2) (b H11 - 2c H12 + a H22)/pi^2."""
    from periods import R1, R12, qrel, vrel, l1sq, msq
    rng = np.random.default_rng(5)
    pi_v = P1.cross(P2)
    pi2 = pi_v.dot(pi_v)
    nq = Q1.cross(Q2)
    kappa = sp.I / 2 * (Q1.dot(P1) + Q2.dot(P2)) / pi_v.dot(nq)
    b_, a_, c_ = P2.dot(P2), P1.dot(P1), P1.dot(P2)
    k11 = -sp.I / 2 * b_ * Q1.dot(P1) / (pi2 * l1sq * R1)
    psum = P1 + P2
    k112 = sp.I / 2 * psum.dot(psum) * qrel.dot(vrel) / (pi2 * msq * R12)

    def D(e):
        return sum(PS[i] * dq(e, i) for i in range(6))

    res1 = D(k11) - sum(sp.diff(kappa, P1[i]) * Q1[i] for i in range(3)) / R1**3
    res12 = D(k112) + sum((sp.diff(kappa, P1[i]) - sp.diff(kappa, P2[i])) * qrel[i] for i in range(3)) / R12**3
    om = -sum((sp.diff(k11, P1[i]) - sp.diff(k11, P2[i])) * qrel[i] for i in range(3)) / R12**3 \
        + sum(sp.diff(k112, P1[i]) * Q1[i] for i in range(3)) / R1**3
    f_res = [lam(res1), lam(res12)]
    f_om = lam(om)
    print("\n== 5. reduced transport vs R^6 anomaly (planar orbits, L = 0) ==", file=out)
    for trial in range(4):
        p = planar(rng)
        al, be, ga = rnd(rng, 3)
        q = leaf_point(np.zeros(6, complex), p, al, be, ga)
        r1 = np.sqrt(q[:3] @ q[:3])
        r12 = np.sqrt((q[:3] - q[3:]) @ (q[:3] - q[3:]))
        args = list(q) + list(p) + [r1, r12]
        rr = [abs(complex(f(*args))) for f in f_res]
        Pi = integrate([f_om], q, p)[0]
        H = integrate([ddJ[0, 0], ddJ[0, 1], ddJ[1, 1]], q, p)
        a, b, c = p[:3] @ p[:3], p[3:] @ p[3:], p[:3] @ p[3:]
        pred = -0.5j * (b * H[0] - 2 * c * H[1] + a * H[2]) / (a * b - c * c)
        print(f"  trial {trial}: |D k1_1 - {{kappa,V1}}| = {rr[0]:.1e}, |D k1_12 - {{kappa,V12}}| = {rr[1]:.1e};"
              f"  period = {Pi:.10f},  predicted = {pred:.10f},  |diff| = {abs(Pi - pred):.1e}", file=out)


if __name__ == "__main__":
    with open("out_sector.txt", "a") as fh:
        class Tee2:
            def write(self, s):
                sys.stdout.write(s)
                fh.write(s)

            def flush(self):
                sys.stdout.flush()
        reduced_check(Tee2())
