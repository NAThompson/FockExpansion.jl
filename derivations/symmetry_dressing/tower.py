"""Thread B: above algebraic symbols in the q-graded calculus of ../symmetry_pseudo.

 1. Logs lift B1: for ANY free invariant F(p, M), s1 = {F, W1} solves D s1 = {F, V1} (W1 the logarithmic primitive
    of V1), and the coefficient of the logarithm is (Z1/4) {F, a}/a^(3/2), a = p1^2: zero iff B1.
    Example violating B1: F = q1_x p2_y - q2_y p1_x.  Control: F = p1_x p2_y (satisfies B1: no log).
 2. Hydrogen: the algebraic integral p_inf (closed form of ../symmetry_pseudo) is the future asymptotic momentum,
    and its Taylor coefficients in Z are the iterated integrals along free orbits with base point t = +infinity
    (Dyson series of the classical wave map): s1 = -int_0^inf grad V, s2 = second-order term, to quadrature
    accuracy; s^j(q + t p, p) -> 0 as t -> +infinity.  Control: base point t = -infinity does not match.
 3. Genus count for three radicals (Riemann-Hurwitz).
"""
import mpmath as mp
import sympy as sp

out = []
def say(s=""):
    print(s, flush=True); out.append(s)

# ---- 1. logs lift B1 ----
q1 = sp.symbols("q1x q1y q1z"); q2 = sp.symbols("q2x q2y q2z"); p1 = sp.symbols("p1x p1y p1z"); p2 = sp.symbols("p2x p2y p2z")
Q, Pm = list(q1 + q2), list(p1 + p2)
Z1 = sp.Symbol("Z1")
def br(A, B):
    return sum(sp.diff(A, p) * sp.diff(B, q) - sp.diff(A, q) * sp.diff(B, p) for q, p in zip(Q, Pm))
T = sum(p**2 for p in Pm) / 2
a = sum(p**2 for p in p1); r1 = sp.sqrt(sum(q**2 for q in q1)); B1 = sum(q * p for q, p in zip(q1, p1))
Lg = sp.log((B1 + sp.sqrt(a) * r1) / (B1 - sp.sqrt(a) * r1))
W1 = -Z1 / (2 * sp.sqrt(a)) * Lg
V1 = -Z1 / r1
pt = dict(zip(Q + Pm, [sp.Rational(n, d) for n, d in ((3, 7), (-2, 5), (4, 9), (1, 3), (5, 8), (-7, 6), (2, 3), (1, 4), (-3, 5), (6, 7), (-1, 2), (4, 5))]))
pt[Z1] = sp.Rational(3, 2)
say("1. logs lift B1")
say(f"   D W1 = V1 at a rational point: residual {abs(complex(sp.N((br(T, W1) - V1).subs(pt), 30))):.1e}")
for name, F in (("q1_x p2_y - q2_y p1_x (violates B1)", q1[0] * p2[1] - q2[1] * p1[0]), ("p1_x p2_y (satisfies B1)", p1[0] * p2[1]),
                ("(q1_x p2_y - q2_y p1_x)^2 p1_z", (q1[0] * p2[1] - q2[1] * p1[0]) ** 2 * p1[2])):
    s1 = br(F, W1)
    res = sp.N((br(T, s1) - br(F, V1)).subs(pt), 30)
    Lsym = sp.Symbol("LOG")
    coeff = sp.diff(s1.subs(Lg, Lsym), Lsym)
    pred = Z1 / 4 * br(F, a) / a ** sp.Rational(3, 2)
    d = sp.N((coeff - pred).subs(pt), 30)
    say(f"   F = {name}: D{{F,W1}} - {{F,V1}} = {abs(complex(res)):.1e};  log coefficient - (Z1/4){{F,a}}/a^(3/2) = {abs(complex(d)):.1e};"
        f"  log coefficient = {sp.N(pred.subs(pt), 12)}")

# ---- 2. hydrogen: p_inf as the Dyson series from t = +infinity ----
mp.mp.dps = 30
def cross(u, v): return mp.matrix([u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]])
def dot(u, v): return sum(u[i]*v[i] for i in range(3))
def pinf(q, p, Z):
    r = mp.sqrt(dot(q, q)); k = mp.sqrt(dot(p, p) - 2*Z/r); l = cross(q, p)
    A = cross(p, l) - Z*q/r
    return k*(k*cross(l, A) - Z*A)/(k*k*dot(l, l) + Z*Z)
q0 = mp.matrix([mp.mpf(3)/7, -mp.mpf(2)/5, mp.mpf(4)/9]); p0 = mp.matrix([mp.mpf(2)/3, mp.mpf(1)/4, -mp.mpf(3)/5])
say()
say("2. hydrogen, H = p^2/2 - Z/r:  p_inf = p + Z s1 + Z^2 s2 + ...")
# (a) true flow, Z = 0.3
Zv = mp.mpf("0.3")
def rhs(t, y):
    r3 = mp.sqrt(y[0]**2 + y[1]**2 + y[2]**2)**3
    return [y[3], y[4], y[5], -Zv*y[0]/r3, -Zv*y[1]/r3, -Zv*y[2]/r3]
mp.mp.dps = 20
sol = mp.odefun(rhs, 0, list(q0) + list(p0))
pI = pinf(q0, p0, Zv)
for tt in (50, 400):
    y = sol(tt)
    # extrapolate: p(inf) = p(t) + O(1/t); use conservation: compare p_inf evaluated at the evolved point (must be constant)
    pe = pinf(mp.matrix(y[:3]), mp.matrix(y[3:]), Zv)
    say(f"   true flow to t = {tt}: |p_inf(q(t), p(t)) - p_inf(q, p)| = {mp.nstr(mp.norm(pe - pI), 3)};  |p(t) - p_inf| = {mp.nstr(mp.norm(mp.matrix(y[3:]) - pI), 3)}")
mp.mp.dps = 30
# (b) Taylor coefficients in Z
s1 = mp.matrix([mp.diff(lambda z: pinf(q0, p0, z)[i], 0, 1) for i in range(3)])
s2 = mp.matrix([mp.diff(lambda z: pinf(q0, p0, z)[i], 0, 2) for i in range(3)]) / 2
F = lambda t: (q0 + t*p0) / mp.sqrt(dot(q0 + t*p0, q0 + t*p0))**3        # -grad V / Z on the free orbit ... force = -Z F
mp.mp.dps = 20
d1p = mp.matrix([-mp.quad(lambda t: F(t)[i], [0, 1, 10, mp.inf]) for i in range(3)])
d1m = mp.matrix([+mp.quad(lambda t: F(-t)[i], [0, 1, 10, mp.inf]) for i in range(3)])
say(f"   s1 = dp_inf/dZ at Z = 0: {[mp.nstr(x, 12) for x in s1]}")
say(f"   |s1 - (-int_0^+inf (q+tp)/|q+tp|^3 dt)| = {mp.nstr(mp.norm(s1 - d1p), 3)};   control, base point -inf: {mp.nstr(mp.norm(s1 - d1m), 3)}")
# second order: p(inf) = p - Z int F(q(t)) dt, q(t) = q + t p + Z dq(t), dq'' = -F(q + t p), dq(0) = dq'(0) = 0
def dq(t):
    return mp.matrix([-mp.quad(lambda u: (t - u) * F(u)[i], mp.linspace(0, t, 4)) for i in range(3)])
def dF(t):  # derivative of x/|x|^3 at x = q + t p in direction dq(t)
    x = q0 + t*p0; r = mp.sqrt(dot(x, x)); d = dq(t)
    return d / r**3 - 3 * x * dot(x, d) / r**5
mp.mp.dps = 15
d2 = mp.matrix([-mp.quad(lambda t: dF(t)[i], [0, 1, 4, 16, 64, mp.inf]) for i in range(3)])
say(f"   s2 = (1/2) d^2 p_inf/dZ^2: {[mp.nstr(x, 10) for x in s2]}")
say(f"   |s2 - second-order Dyson integral from t = +inf| = {mp.nstr(mp.norm(s2 - d2), 3)}  (nested quadrature; integrand ~ ln t / t^2)")
mp.mp.dps = 30
for tt in (mp.mpf(10)**2, mp.mpf(10)**4, mp.mpf(10)**6):
    qq = q0 + tt*p0
    a1 = mp.norm(mp.matrix([mp.diff(lambda z: pinf(qq, p0, z)[i], 0, 1) for i in range(3)]))
    a2 = mp.norm(mp.matrix([mp.diff(lambda z: pinf(qq, p0, z)[i], 0, 2) for i in range(3)])) / 2
    b1 = mp.norm(mp.matrix([mp.diff(lambda z: pinf(q0 - tt*p0, p0, z)[i], 0, 1) for i in range(3)]))
    say(f"   t = {mp.nstr(tt, 3)}: |s1(q+tp)| = {mp.nstr(a1, 3)}, |s2(q+tp)| = {mp.nstr(a2, 3)};  control |s1(q-tp)| = {mp.nstr(b1, 3)}")

# ---- 3. genus ----
say()
say("3. Riemann-Hurwitz for C(t)(sqrt Q1, sqrt Q2, sqrt Q12) (three quadratics, 6 distinct roots; (Z_2)^3 cover of P^1):")
deg, branch = 8, 6
g = ((-2) * deg + branch * (deg // 2)) // 2 + 1
say(f"   2g - 2 = 8(-2) + 6*4  =>  g = {g};  quotients: three elliptic curves y^2 = Q_i Q_j, one genus-2 curve y^2 = Q1 Q2 Q12, 1+1+1+2 = 5")
say("   two radicals: 2g - 2 = 4(-2) + 4*2  =>  g = 1 (the curve of ../symmetry_pseudo)")
open("out_tower.txt", "w").write("\n".join(out) + "\n")
