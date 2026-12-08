"""Controls designed for this audit.
(1) Sharpness of the residue argument of README section 4 (no intertwiners between parameter values):
    for ONE electron (R^3, shell p^2 = 2E, so a = p^2 is constant on the shell) the same argument only gives
    2 (Z' - Z)/sqrt(a) in iQ, and this is attained: the so(2,1) ladder operator
        D = q.grad - kappa r + Z/kappa + 1,     E = -kappa^2/2,
    is a first-order differential operator with coefficients in C[q, r], not in {A H_Z}, and
        H_{Z+kappa} D = R H_Z,    R = (1/r) G r - H_{Z+kappa} r/kappa,   G = D + (r/kappa) H_Z.
    So the corollary would be FALSE without the last step ("a_j is not constant on M_E"), and the method detects
    exactly the known exception.  Checked symbolically on a generic function.
(2) Hydrogen asymptotic momentum (README section 2 control): {h, p_inf} = 0 classically.
Run: ~/.venvs/sao/bin/python a5_controls.py > out_a5_controls.txt
"""
import sympy as sp
import mpmath as mp

x, y, z = sp.symbols("x y z", real=True)
Z, kap = sp.symbols("Z kappa", positive=True)
r = sp.sqrt(x**2 + y**2 + z**2)
X = (x, y, z)
lap = lambda u: sum(sp.diff(u, v, 2) for v in X)
eul = lambda u: sum(v * sp.diff(u, v) for v in X)
H = lambda u, Zc: -lap(u) / 2 - Zc / r * u + kap**2 / 2 * u
D = lambda u: eul(u) - kap * r * u + (Z / kap + 1) * u
G = lambda u: D(u) + r / kap * H(u, Z)
R = lambda u: G(r * u) / r - H(r * u, Z + kap) / kap

print("== 1. so(2,1) ladder: H_{Z+kappa} D - R H_Z applied to test functions ==")
tests = {"exp(a x + b y) r^3 (x + 2 z)/(1 + y^2)": sp.exp(sp.Rational(1, 3) * x - sp.Rational(2, 5) * y) * r**3 * (x + 2 * z) / (1 + y**2),
         "cos(x y) z + r exp(-z/3)": sp.cos(x * y) * z + r * sp.exp(-z / 3)}
pt = {x: sp.Rational(3, 7), y: sp.Rational(-5, 4), z: sp.Rational(2, 3), Z: sp.Rational(7, 5), kap: sp.Rational(3, 2)}
for name, u in tests.items():
    e = H(D(u), Z + kap) - R(H(u, Z))
    val = sp.N(e.subs(pt), 40)
    size = sp.N(H(D(u), Z + kap).subs(pt), 40)
    print(f"  u = {name}: |H' D u - R H u| = {abs(val):.2e}   (|H' D u| = {abs(size):.3e})")
u0 = sp.exp(-Z * r)
print("  ground state, kappa = Z: D e^{-Z r} =", sp.simplify(D(u0).subs(kap, Z) / u0), "* e^{-Z r}   (the n = 2 s-state of charge 2Z at the same E)")
print("  first-order graded equation of section 4 for d0 = i q.p - kappa r, delta = Z' - Z = kappa, on a = p^2 = -kappa^2:")
px, py, pz = sp.symbols("p_x p_y p_z")
d0 = sp.I * (x * px + y * py + z * pz) - kap * r
Dd0 = sum(p_ * sp.diff(d0, v) for p_, v in zip((px, py, pz), X))
rhs = -sp.I * (-(Z + kap) / r + Z / r) * d0
diff = sp.simplify((Dd0 - rhs).subs(pz**2, -kap**2 - px**2 - py**2))
diff = sp.simplify(sp.expand(Dd0 - rhs).subs(pz**2, -kap**2 - px**2 - py**2))
print("     D d0 + i (V' - V) d0 =", sp.simplify(sp.expand((Dd0 - rhs)) - sp.I * (px**2 + py**2 + pz**2 + kap**2)), "+ i (p^2 + kappa^2)   [vanishes on the shell]")
print("     residue test: 2 delta / sqrt(a) = 2 kappa/(+- i kappa) = -+ 2 i, in iQ: the test is passed, as it must be.")

print("\n== 2. hydrogen p_inf (classical) ==")
mp.mp.dps = 30
def pinf(q, p, Zc):
    q = mp.matrix(q); p = mp.matrix(p)
    cr = lambda a, b: mp.matrix([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])
    dt = lambda a, b: sum(a[i] * b[i] for i in range(3))
    rr = mp.sqrt(dt(q, q)); l = cr(q, p); k = mp.sqrt(dt(p, p) - 2 * Zc / rr)
    Av = cr(p, l) - Zc * q / rr
    return k * (k * cr(l, Av) - Zc * Av) / (k**2 * dt(l, l) + Zc**2)
q0 = [mp.mpf(3) / 7, mp.mpf(-5) / 4, mp.mpf(2) / 3]; p0 = [mp.mpf(1) / 2, mp.mpf(4) / 5, mp.mpf(-1) / 3]; Zc = mp.mpf(3) / 5
def flowdot(i):
    # {h, p_inf_i} = p.d_q p_inf_i - d_q h . d_p p_inf_i,  h = p^2/2 - Z/r
    rr = mp.sqrt(sum(a * a for a in q0))
    tot = 0
    for j in range(3):
        fq = lambda s: pinf([q0[m] + (s if m == j else 0) for m in range(3)], p0, Zc)[i]
        fp = lambda s: pinf(q0, [p0[m] + (s if m == j else 0) for m in range(3)], Zc)[i]
        tot += p0[j] * mp.diff(fq, 0) - (Zc * q0[j] / rr**3) * mp.diff(fp, 0)
    return tot
print("  {h, p_inf} =", [mp.nstr(flowdot(i), 3) for i in range(3)], "  |p_inf|^2 - (p^2 - 2Z/r) =", mp.nstr(sum(a * a for a in pinf(q0, p0, Zc)) - (sum(a * a for a in p0) - 2 * Zc / mp.sqrt(sum(a * a for a in q0))), 3))
print("  p_inf at Z -> 0 minus p:", [mp.nstr(pinf(q0, p0, mp.mpf(10) ** -25)[i] - p0[i], 3) for i in range(3)])
print("  (classical statement only: no quantum (hbar) correction of p_inf is computed here or in the README.)")
