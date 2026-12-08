"""Hydrogen control (R^3, H = -1/2 Delta - Z/r - E): the dressing Phi and the dressed conformal generators.

Phi(r^l Y_l) = F_l(r) Y_l,   F_l = r^l sum_j c_j(l) r^j,   j (j + 2l + 1) c_j = -2 Z c_{j-1} - 2 E c_{j-2}
            = r^l exp(-kappa r) 1F1(l + 1 - Z/kappa; 2l + 2; 2 kappa r),  kappa^2 = -2E.
Checks (exact, symbolic in l, Z, E, to series order J):
 1. the 1F1 closed form;  2. lowering ladder (d/dr + (l+1)/r - Z/l) F_l = (2l+1) F_{l-1};
 3. raising ladder (-d/dr + l/r - Z/(l+1)) F_l = gamma_l F_{l+1}, gamma_l = (2E(l+1)^2 + Z^2)/((2l+3)(l+1)^2);
    (2, 3: Phi d_k Phi^-1 = lowering part of (grad - Z xhat/l), Phi K_k Phi^-1 = ((2l+1)/gamma_l) x raising part
    of (-grad - Z xhat/(l+1)));  4. Cartesian (exact at rational points, graded): the Runge-Lenz vector
    A = 1/2 (p x L - L x p) - Z xhat = l Phi d Phi^-1 + (gamma_l (l+1)/(2l+1)) Phi K Phi^-1 on Phi(H_l)\n    (K_k = 2 x_k x.d - r^2 d_k + x_k).
Controls that must fail: ladder with Z/(l+1) in place of Z/l; Runge-Lenz with the wrong charge.
"""
import sympy as sp
from sympy import Rational as Q

J = 7
l, Z, E, r, kap = sp.symbols("l Z E r kappa")
out = []
def say(s):
    print(s); out.append(s)

def cs(lv, Zv=Z, Ev=E, J=J):
    c = [sp.Integer(1)]
    for j in range(1, J + 1):
        c.append(sp.cancel((-2 * Zv * c[j - 1] - (2 * Ev * c[j - 2] if j >= 2 else 0)) / (j * (j + 2 * lv + 1))))
    return c

c = cs(l)
# 1. closed form
hyp = sp.series(sp.exp(-kap * r) * sum(sp.rf(l + 1 - Z / kap, m) / sp.rf(2 * l + 2, m) * (2 * kap * r) ** m / sp.factorial(m)
                                       for m in range(J + 1)), r, 0, J + 1).removeO()
ok = all(sp.simplify(sp.expand(hyp.coeff(r, j)).subs(kap**2, -2 * E).subs(kap, sp.sqrt(-2 * E)) - c[j]) == 0 for j in range(J + 1))
say(f"1. Phi = exp(-kappa r) 1F1(Lambda+1-Z/kappa; 2Lambda+2; 2 kappa r), series to r^{J}, symbolic l: {ok}")
say(f"   c_1 = {sp.factor(c[1])}   (Phi^1 = -Z r (Lambda+1)^-1),   c_2 = {sp.factor(c[2])}")
say("   poles of c_j(l) in l: " + ", ".join(sorted({str(s) for j in range(1, J + 1) for s in sp.roots(sp.denom(sp.together(c[j])), l)})) + "  (none at l >= 0: no logs)")

def G(lv):  # F_l = r^l G_l
    return sum(cs(lv)[j] * r**j for j in range(J + 1))

def ser0(e, n):  # e = O(r^n)?
    e = sp.expand(e)
    return all(sp.simplify(e.coeff(r, j)) == 0 for j in range(n))

Gl = G(l)
dG = l * Gl + r * sp.diff(Gl, r)  # r^(1-l) d/dr (r^l G)
say(f"2. (d/dr + (l+1)/r - Z/l) F_l = (2l+1) F_(l-1): {ser0(dG + (l+1)*Gl - Z/l*r*Gl - (2*l+1)*G(l-1), J)}")
say(f"   control, Z/(l+1) instead of Z/l (must be False): {ser0(dG + (l+1)*Gl - Z/(l+1)*r*Gl - (2*l+1)*G(l-1), J)}")
gam = (2 * E * (l + 1) ** 2 + Z**2) / ((2 * l + 3) * (l + 1) ** 2)
say(f"3. (-d/dr + l/r - Z/(l+1)) F_l = gamma_l F_(l+1), gamma_l = (2E(l+1)^2+Z^2)/((2l+3)(l+1)^2): "
    f"{ser0(-dG + l*Gl - Z/(l+1)*r*Gl - gam*r**2*G(l+1), J)}")

# 4. Cartesian, exact at rational points with rational r.  Functions are lists of graded pieces g_d(x) (degree d).
x, y, z = X = sp.symbols("x y z")
R = sp.sqrt(x**2 + y**2 + z**2)
pts = [dict(zip(X, p)) for p in [(1, 2, 2), (2, -3, 6), (-1, 4, 8), (4, 4, -7), (2, 6, 9)]]
Zn, En = Q(7, 3), Q(-5, 11)

def Phi(h, lv, J=5):  # graded pieces of Phi h, h harmonic of degree lv
    cc = cs(lv, Zn, En, J)
    return {lv + j: cc[j] * R**j * h for j in range(J + 1)}

def grad(k, f): return {d - 1: sp.diff(g, X[k]) for d, g in f.items()}
def mul(fun, f, shift=0): return {d + shift: fun * g for d, g in f.items()}
def add(*fs):
    o = {}
    for f in fs:
        for d, g in f.items(): o[d] = o.get(d, 0) + g
    return o
def scal(a, f): return {d: a * g for d, g in f.items()}
def Lt(i, f):  # x cross grad, component i (degree preserving)
    j, k = (i + 1) % 3, (i + 2) % 3
    return {d: X[j] * sp.diff(g, X[k]) - X[k] * sp.diff(g, X[j]) for d, g in f.items()}
def equal(f, g, dmax):
    for d in set(f) | set(g):
        if d > dmax: continue
        e = f.get(d, 0) - g.get(d, 0)
        if any(sp.simplify(e.subs(p)) != 0 for p in pts): return False
    return True
def runge_lenz(k, f, Zc):
    # A = -1/2 [grad x (x cross grad) - (x cross grad) x grad] - Zc xhat   (p = -i grad, L = -i x cross grad)
    i, j = (k + 1) % 3, (k + 2) % 3
    t1 = add(grad(i, Lt(j, f)), scal(-1, grad(j, Lt(i, f))))
    t2 = add(Lt(i, grad(j, f)), scal(-1, Lt(j, grad(i, f))))
    return add(scal(-Q(1, 2), t1), scal(Q(1, 2), t2), mul(-Zc * X[k] / R, f))

harm = {1: [x, z], 2: [x * y, 2 * z**2 - x**2 - y**2], 3: [x * y * z, x**3 - 3 * x * y**2]}
for lv, hs in harm.items():
    g_l = gam.subs({l: lv, Z: Zn, E: En})
    res = []
    for h in hs:
        psi = Phi(h, lv)
        for k in range(3):
            dh = sp.diff(h, X[k])                       # harmonic, degree l-1
            Kh = sp.expand((2 * lv + 1) * X[k] * h - (x**2 + y**2 + z**2) * dh)  # special conformal, degree l+1
            Dd = Phi(dh, lv - 1) if dh != 0 else {}
            Kd = Phi(Kh, lv + 1, 3)
            d0 = lv + 1
            kk = Kd[d0].subs(pts[0])
            A1 = runge_lenz(k, psi, Zn)
            # A psi = a Dd + b Kd: fit a at degree l-1 (if dh != 0), b at degree l+1
            a = b = None
            if dh != 0 and sp.simplify(Dd[lv - 1].subs(pts[0])) != 0:
                a = sp.simplify(A1.get(lv - 1, 0).subs(pts[0]) / Dd[lv - 1].subs(pts[0]))
            if a is not None:
                b = sp.simplify((A1.get(d0, 0) - a * Dd.get(d0, 0)).subs(pts[0]) / kk)
                okA = equal(A1, add(scal(a, Dd), scal(b, Kd)), lv + 3)
                A2 = runge_lenz(k, psi, Zn + 1)
                bad = equal(A2, add(scal(a, Dd), scal(b, Kd)), lv + 3)
                res.append((a, b, okA, bad))
    a, b = res[0][0], res[0][1]
    say(f"4. l={lv}: A_k Phi(h) = a Phi(d_k h) + b Phi(K_k h), a = {a}, b = {b}  [expected a = l = {lv}, "
        f"b = gamma_l (l+1)/(2l+1) = {sp.nsimplify(g_l*(lv+1)/(2*lv+1))}]: "
        f"{all(t[2] and t[0]==a and t[1]==b for t in res)} on {len(res)} (h,k) pairs, degrees <= l+3;"
        f" control with charge Z+1 (must be False): {any(t[3] for t in res)}")
say("   So on regular solutions of energy E:  Phi grad Phi^-1 = (1/Lambda) x lowering part of Runge-Lenz A,")
say("   Phi K Phi^-1 = ((2Lambda+1)/((Lambda+1) gamma_Lambda)) x raising part of A: first order in Z, differential on each l.")
open("out_hydrogen.txt", "w").write("\n".join(out) + "\n")
