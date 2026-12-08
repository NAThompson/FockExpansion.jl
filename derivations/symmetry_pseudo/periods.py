"""Second-order (Z1*lambda) obstruction on the elliptic curve y^2 = Q1(t) Q12(t) of a free orbit.

Conventions (README section 1): {A,B} = d_pA.d_qB - d_qA.d_pB, D = p.d_q, V1 = -Z1/r1, V12 = lam/r12, Z1 = lam = 1.
  s1_1  = -(q1 x u).l1/(|l1|^2 r1),   s1_12 = (q x w).(q x v)/(|q x v|^2 r12)      (u = df/dp1|_L, w = (d_p1 - d_p2) f|_L)
  omega[f] = {s1_1, V12} + {s1_12, V1}                      (the mixed source of D s2)
  J        = [ (q1 x v).(q x v) r12/(|q x v|^2 r1^3) - (q1 x v).l1/(|l1|^2 r1 r12) ] / |v|^2
  I_v      = oint_c J dt   (c: around the two roots of Q1),      K = d_q I_v  (the "kick")
Claim tested here:  oint_c omega[f] dt = u.d_q1 I_v + w2.d_q2 I_v   (u = df/dp1|_L, w2 = df/dp2|_L).

r1, r12 are kept as independent symbols R1, R12 (chain rule by hand) so that branches can be followed on contours.
Run: ~/.venvs/sao/bin/python periods.py  -> out_periods.txt
"""
import sys
import numpy as np
import sympy as sp

Q1 = sp.Matrix(sp.symbols("q1x q1y q1z"))
Q2 = sp.Matrix(sp.symbols("q2x q2y q2z"))
P1 = sp.Matrix(sp.symbols("p1x p1y p1z"))
P2 = sp.Matrix(sp.symbols("p2x p2y p2z"))
R1, R12 = sp.symbols("R1 R12")
Lsym = sp.Matrix(sp.symbols("Lx Ly Lz"))
QS = list(Q1) + list(Q2)
PS = list(P1) + list(P2)
ARGS = QS + PS + [R1, R12]
Lexpr = Q1.cross(P1) + Q2.cross(P2)
qrel = Q1 - Q2
vrel = P1 - P2
l1 = Q1.cross(P1)
l1sq = l1.dot(l1)
qxv = qrel.cross(vrel)
msq = qxv.dot(qxv)
Asq = vrel.dot(vrel)


def dq(expr, i):
    """total d/dq_i (i = 0..5) with R1 = |q1|, R12 = |q1 - q2|"""
    out = sp.diff(expr, QS[i])
    if i < 3:
        out += sp.diff(expr, R1) * Q1[i] / R1 + sp.diff(expr, R12) * qrel[i] / R12
    else:
        out += -sp.diff(expr, R12) * qrel[i - 3] / R12
    return out


def lam(expr):
    return sp.lambdify(ARGS, expr, "numpy", cse=True)


J = ((Q1.cross(vrel)).dot(qxv) * R12 / (msq * R1**3) - (Q1.cross(vrel)).dot(l1) / (l1sq * R1 * R12)) / Asq


def omega_of_f(f):
    """f: sympy expression in PS and Lsym. Returns (omega expr in ARGS, u, w2 as expressions in ARGS)."""
    sub = dict(zip(Lsym, Lexpr))
    u = sp.Matrix([sp.diff(f, P1[i]) for i in range(3)]).subs(sub)
    w2 = sp.Matrix([sp.diff(f, P2[i]) for i in range(3)]).subs(sub)
    w = u - w2
    s11 = -(Q1.cross(u)).dot(l1) / (l1sq * R1)
    s112 = (qrel.cross(w)).dot(qxv) / (msq * R12)
    t1 = -sum((sp.diff(s11, P1[i]) - sp.diff(s11, P2[i])) * qrel[i] for i in range(3)) / R12**3
    t2 = sum(sp.diff(s112, P1[i]) * Q1[i] for i in range(3)) / R1**3
    return t1 + t2, u, w2


def roots2(c0, c1, c2):
    d = np.sqrt(complex(c1 * c1 - 4 * c2 * c0))
    return (-c1 + d) / (2 * c2), (-c1 - d) / (2 * c2)


def orbit_data(q, p):
    q1, q2, p1, p2 = q[:3], q[3:], p[:3], p[3:]
    a = p1 @ p1
    tq1 = roots2(q1 @ q1, 2 * q1 @ p1, a)
    d, v = q1 - q2, p1 - p2
    A = v @ v
    tq12 = roots2(d @ d, 2 * d @ v, A)
    return a, tq1, A, tq12


def contour_v(q, p, n=None, mu=None):
    """ellipse with foci at the roots of Q1; on it r1 = sqrt(a) e sinh(mu + i theta) exactly; r12 followed by continuity."""
    a, (tp, tm), A, s = orbit_data(q, p)
    c, e = (tp + tm) / 2, (tp - tm) / 2
    if mu is None:  # largest ellipse not containing the roots of Q12, with margin
        mus = [abs(np.arccosh((x - c) / e).real) for x in s]
        mu = 0.5 * min(mus)
    if n is None:  # trapezoid rule: error ~ exp(-n mu / 2)
        n = int(max(600, 100 / mu))
    th = 2 * np.pi * np.arange(n) / n
    z = mu + 1j * th
    t = c + e * np.cosh(z)
    dt = e * np.sinh(z) * 1j * (2 * np.pi / n)
    r1 = np.sqrt(complex(a)) * e * np.sinh(z)
    d0, v0 = (q[:3] - q[3:]), (p[:3] - p[3:])
    q12 = d0 @ d0 + 2 * (d0 @ v0) * t + A * t * t
    r12 = np.sqrt(q12)
    for k in range(1, n):
        if (r12[k] * np.conj(r12[k - 1])).real < 0:
            r12[k:] *= -1
    assert abs(r12[-1] - r12[0]) < abs(r12[-1] + r12[0]), "r12 not single valued on the contour"
    return t, dt, r1, r12, mu


def contour_b(q, p, n=None, mu=None):
    """second cycle: ellipse with foci at one root of Q1 and one of Q12. Only for integrands odd in r1 and in r12:
    r1 := principal sqrt, r12 := (r1 r12)/r1 with the product followed by continuity."""
    a, (tp, tm), A, (sp_, sm) = orbit_data(q, p)
    c, e = (tp + sp_) / 2, (tp - sp_) / 2
    if mu is None:
        mus = [abs(np.arccosh((x - c) / e).real) for x in (tm, sm)]
        mu = 0.5 * min(mus)
    if n is None:
        n = int(max(2000, 100 / mu))
    th = 2 * np.pi * np.arange(n) / n
    z = mu + 1j * th
    t = c + e * np.cosh(z)
    dt = e * np.sinh(z) * 1j * (2 * np.pi / n)
    rest = np.sqrt((t - tm) * (t - sm))
    for k in range(1, n):
        if (rest[k] * np.conj(rest[k - 1])).real < 0:
            rest[k:] *= -1
    prod = np.sqrt(complex(a * A)) * e * np.sinh(z) * rest
    r1 = np.sqrt(a * (t - tp) * (t - tm))
    return t, dt, r1, prod / r1, mu


def integrate(funcs, q, p, contour=contour_v, **kw):
    t, dt, r1, r12, mu = contour(q, p, **kw)
    args = [q[i] + t * p[i] for i in range(6)] + [p[i] + 0 * t for i in range(6)] + [r1, r12]
    return np.array([np.sum(f(*args) * dt) for f in funcs])


J_f = lam(J)
dJ_f = [lam(dq(J, i)) for i in range(6)]


def kick(q, p, contour=contour_v, **kw):
    return integrate(dJ_f, q, p, contour, **kw)


def leaf_point(q0, p, al, be, ga):
    p1, p2 = p[:3], p[3:]
    return q0 + np.concatenate([al * p1 + ga * p2, ga * p1 + be * p2])


def rnd(rng, n, cplx=True):
    x = rng.normal(size=n)
    return x + 1j * rng.normal(size=n) if cplx else x.astype(complex)


def rank_report(M, name, out):
    s = np.linalg.svd(M, compute_uv=False)
    s = s / s[0]
    print(f"  {name}: singular values / largest = " + " ".join(f"{x:.2e}" for x in s), file=out)
    return s


def main(out):
    rng = np.random.default_rng(7)
    px, py, pz = PS[0], PS[1], PS[2]
    a_, b_, c_ = P1.dot(P1), P2.dot(P2), P1.dot(P2)
    pi_ = P1.cross(P2)
    Lx, Ly, Lz = Lsym
    cands = {
        "p1_x": px,
        "p2_y": PS[4],
        "p1^2/2": a_ / 2,
        "p1.p2": c_,
        "(p1xp2)_z": pi_[2],
        "(p1xp2)_z/|p1xp2|": pi_[2] / sp.sqrt(pi_.dot(pi_)),
        "1/|p1|": 1 / sp.sqrt(a_),
        "L_z p1_x": Lz * px,
        "(p1 x L)_x": (P1.cross(Lsym))[0],
        "L.p1": Lsym.dot(P1),
        "|L|": sp.sqrt(Lsym.dot(Lsym)),
        "L_z": Lz,
        "L_x^2 L_y": Lx**2 * Ly,
        "T": (a_ + b_) / 2,
        "(T-E0) p1_x L_y [in the ideal on T=E0]": None,
    }
    print("== 1. identity  oint_c omega[f] dt = u.dI/dq1 + w2.dI/dq2  and which f survive (vanishing cycle c_v) ==", file=out)
    pts = []
    for k in range(3):
        q, p = rnd(rng, 6), rnd(rng, 6, cplx=(k > 0))
        pts.append((q, p))
    for name, f in cands.items():
        line = f"  f = {name:38s}"
        for q, p in pts:
            if f is None:
                E0 = (p @ p) / 2
                f_ = ((a_ + b_) / 2 - E0) * px * Ly
            else:
                f_ = f
            om, u, w2 = omega_of_f(f_)
            Pi = integrate([lam(om)], q, p)[0]
            K = kick(q, p)
            args = list(q) + list(p) + [1, 1]
            un = np.array([complex(sp.lambdify(ARGS, x, "numpy")(*args)) for x in u])
            wn = np.array([complex(sp.lambdify(ARGS, x, "numpy")(*args)) for x in w2])
            pred = un @ K[:3] + wn @ K[3:]
            line += f" |Pi|={abs(Pi):.3e} |Pi-pred|={abs(Pi - pred):.1e};"
        print(line, file=out)

    print("\n== 2. second cycle c_b (through one root of Q1 and one of Q12): same f, |period| ==", file=out)
    for name in ["p1_x", "p1^2/2", "(p1xp2)_z/|p1xp2|", "(p1 x L)_x", "|L|", "L_z", "T"]:
        om, u, w2 = omega_of_f(cands[name])
        line = f"  f = {name:20s}"
        for q, p in pts:
            Pi = integrate([lam(om)], q, p, contour_b)[0]
            line += f" {abs(Pi):.3e}"
        print(line, file=out)

    print("\n== 3. rank of the kicks K = d_q I_v over orbits of one leaf {p, L fixed}; K.p = 0 always ==", file=out)
    for label, shell in [("E != 0, real p", "real"), ("E != 0, complex p", "cplx"), ("E = 0 (null p)", "null")]:
        q0 = rnd(rng, 6)
        if shell == "real":
            p = rnd(rng, 6, cplx=False)
        elif shell == "cplx":
            p = rnd(rng, 6)
        else:
            p = rnd(rng, 6)
            p[5] = 1j * np.sqrt(p[:5] @ p[:5])
        Ks = []
        for k in range(12):
            al, be, ga = rnd(rng, 3)
            q = leaf_point(q0, p, al, be, ga)
            K = kick(q, p)
            Ks.append(K)
        Ks = np.array(Ks)
        print(f"  [{label}]  max |K.p| / |K| |p| = {np.max(np.abs(Ks @ p)) / (np.linalg.norm(Ks) * np.linalg.norm(p)):.1e}", file=out)
        rank_report(Ks, "12 orbits x 6", out)

    print("\n== 4. convergence of the quadrature (n = 300, 600, 1200) at the first point ==", file=out)
    q, p = pts[0]
    for n in (300, 600, 1200):
        print("  n =", n, " K =", np.array2string(kick(q, p, n=n), precision=13), file=out)
    print("  two contours (mu and mu/2): |dK| =", np.linalg.norm(kick(q, p) - kick(q, p, mu=contour_v(q, p)[4] / 2, n=2400)), file=out)

    print("\n== 5. I_v is D-invariant and K transforms as a gradient: |I(q+0.3p) - I(q)| ==", file=out)
    I0 = integrate([J_f], q, p)[0]
    I1 = integrate([J_f], q + 0.3 * p, p)[0]
    print(f"  I_v = {I0:.12f}, shifted: {I1:.12f}", file=out)
    h = 1e-5
    e = rnd(rng, 6)
    fd = (integrate([J_f], q + h * e, p)[0] - integrate([J_f], q - h * e, p)[0]) / (2 * h)
    print(f"  finite difference of I_v vs K.e: {abs(fd - kick(q, p) @ e):.1e}", file=out)


if __name__ == "__main__":
    with open("out_periods.txt", "w") as fh:
        class Tee:
            def write(self, s):
                sys.stdout.write(s)
                fh.write(s)

            def flush(self):
                sys.stdout.flush()
        main(Tee())
