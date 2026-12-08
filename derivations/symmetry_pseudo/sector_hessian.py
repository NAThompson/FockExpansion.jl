"""Direct test of the Hessian formula of README section 5 (Theorem 3, step 3) for arbitrary F:
     sum_i X_i b_i |_C = -(1/|pi|^2) sum_jk H_jk Hess_F(eps_j, eps_k),   {F(nhat), I_c} = sum_i b_i L_i near C,
by finite differences of the numerically integrated g = {F(pihat), I_c} = u.K_1 + w.K_2 (no use of the derivation):
b_i = dg(nu_i) with dL_j(nu_i) = delta_ij, X_i = d/dtheta of the simultaneous rotation about axis i.
Run: ~/.venvs/sao/bin/python sector_hessian.py -> out_sector_hessian.txt"""
import numpy as np
import sympy as sp
from periods import kick, integrate, lam, dq, J, P1, P2, PS, QS, Q1, Q2, leaf_point, rnd

pi_ = P1.cross(P2)
nh = pi_ / sp.sqrt(pi_.dot(pi_))
Fs = {"n_x n_y": nh[0] * nh[1], "n_z": nh[2], "n_x^3 + n_y n_z": nh[0] ** 3 + nh[1] * nh[2]}
Lv = Q1.cross(P1) + Q2.cross(P2)
X = QS + PS
gradL = sp.lambdify(X, sp.Matrix([[sp.diff(Lv[i], x) for x in X] for i in range(3)]), "numpy")
ddJ = [lam(dq(dq(J, 2 + 3 * j), 2 + 3 * k)) for j, k in [(0, 0), (0, 1), (1, 1)]]
out = open("out_sector_hessian.txt", "w")


def rot(i, th, x, R0):
    ax = R0[:, i]
    Kx = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    Rm = np.eye(3) + np.sin(th) * Kx + (1 - np.cos(th)) * Kx @ Kx
    return np.concatenate([Rm @ x[3 * k:3 * k + 3] for k in range(4)])


rng = np.random.default_rng(4)
for name, F in Fs.items():
    du = sp.lambdify(PS, [sp.diff(F, s) for s in PS], "numpy")
    n = sp.Matrix(sp.symbols("n1 n2 n3"))

    def g(x):
        q, p = x[:6], x[6:]
        K = kick(q, p)
        return np.array(du(*p), complex) @ K

    for trial in range(2):
        # random rotated plane, real p, complex planar q on C
        A = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        p = np.concatenate([A[:, :2] @ rng.normal(size=2), A[:, :2] @ rng.normal(size=2)]).astype(complex)
        al, be, ga = rnd(rng, 3)
        q = leaf_point(np.zeros(6, complex), p, al, be, ga)
        x0 = np.concatenate([q, p])
        h1, h2 = 2e-4, 2e-3

        def b(x):  # b[i] = dg(nu_i), nu = G^T (G G^T)^-1 (bilinear)
            G = np.array(gradL(*x), complex)
            nu = G.T @ np.linalg.inv(G @ G.T)
            grad = np.array([(g(x + h1 * e) - g(x - h1 * e)) / (2 * h1) for e in np.eye(12)])
            return grad @ nu

        R0 = np.eye(3)
        anom = sum((b(rot(i, h2, x0, R0))[i] - b(rot(i, -h2, x0, R0))[i]) / (2 * h2) for i in range(3))
        # prediction
        p1, p2 = p[:3].real, p[3:].real
        pi = np.cross(p1, p2)
        nhat = pi / np.linalg.norm(pi)
        eps = [np.cross(nhat, p2), -np.cross(nhat, p1)]
        # normal-normal Hessian of I_c: rotate to the frame where the plane is z = 0
        e1 = p1 / np.linalg.norm(p1)
        Rf = np.array([e1, np.cross(nhat, e1), nhat])  # rows: new axes
        qz, pz = np.concatenate([Rf @ q[:3], Rf @ q[3:]]), np.concatenate([Rf @ p[:3], Rf @ p[3:]])
        H = integrate(ddJ, qz, pz)
        Hm = np.array([[H[0], H[1]], [H[1], H[2]]])
        # spherical Hessian of F at nhat on tangent vectors: second derivative of F(n + x)/normalised
        s, t_ = sp.symbols("s t_")
        def hessF(v, w):
            vec = sp.Matrix(nhat) + s * sp.Matrix(v) + t_ * sp.Matrix(w)
            vec = vec / sp.sqrt(vec.dot(vec))
            Fn_ = F.subs({nh[0]: n[0], nh[1]: n[1], nh[2]: n[2]})
            return complex(sp.diff(Fn_.subs(dict(zip(n, vec))), s, t_).subs({s: 0, t_: 0}))
        pred = -sum(Hm[j, k] * hessF(eps[j] , eps[k]) for j in range(2) for k in range(2)) / (pi @ pi)
        line = f"F = {name:16s} trial {trial}: sum X_i b_i = {anom:.6f}   formula = {pred:.6f}   rel.diff = {abs(anom - pred) / abs(pred):.1e}"
        print(line)
        out.write(line + "\n")
        out.flush()
