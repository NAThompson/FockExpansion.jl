"""Priority 2 controls: hydrogen closed form and ladders (symbolic in l), Runge-Lenz reduction (generic radial function),
two-nucleus transmutation (lam = 0: log-free dressing, verified against the R^6 equation through degree 6)."""
import sympy as sp
from aud_core import r1, r2, r12, C, RHO2, lapS
l, Z, E, r, kap = sp.symbols("l Z E r kappa")
J = 10
def cs(lv, J=J):
    c = [sp.Integer(1)]
    for j in range(1, J + 1):
        c.append(sp.cancel((-2*Z*c[j-1] - (2*E*c[j-2] if j >= 2 else 0)) / (j*(j + 2*lv + 1))))
    return c
c = cs(l)
# closed form: coefficients of exp(-k r) 1F1(l+1-Z/k; 2l+2; 2 k r) by Cauchy product, compared after k^2 -> -2E
hyp = [sum((-kap)**(j-m)/sp.factorial(j-m) * sp.rf(l+1-Z/kap, m)/sp.rf(2*l+2, m) * (2*kap)**m/sp.factorial(m) for m in range(j+1)) for j in range(J+1)]
def red(e):
    e = sp.Poly(sp.expand(sp.cancel(e)*sp.Integer(1)), kap) if False else sp.expand(sp.cancel(sp.together(e)))
    num, den = sp.fraction(sp.together(e))
    pn = sp.Poly(num, kap); out = 0
    for (k,), co in pn.terms():
        out += co * ((-2*E)**(k//2)) * (kap if k % 2 else 1)
    return sp.cancel(out/den)
print(f"hydrogen 1F1 closed form, symbolic l, to r^{J}:", all(sp.simplify(red(hyp[j]) - c[j]) == 0 for j in range(J+1)))
G = lambda lv: sum(cs(lv)[j]*r**j for j in range(J+1))
Gl = G(l); dG = l*Gl + r*sp.diff(Gl, r)
z0 = lambda e, n: all(sp.cancel(sp.expand(e).coeff(r, j)) == 0 for j in range(n))
gam = (2*E*(l+1)**2 + Z**2)/((2*l+3)*(l+1)**2)
print("lowering ladder:", z0(dG + (l+1)*Gl - Z/l*r*Gl - (2*l+1)*G(l-1), J), "  raising ladder:", z0(-dG + l*Gl - Z/(l+1)*r*Gl - gam*r**2*G(l+1), J-1))
print("   control gamma with (2l+1) in place of (2l+3) (must be False):", z0(-dG + l*Gl - Z/(l+1)*r*Gl - gam*(2*l+3)/(2*l+1)*r**2*G(l+1), J-1))
dens = sp.lcm([sp.denom(sp.together(x)) for x in c])
print("   poles of c_j(l):", sorted(sp.roots(sp.Poly(dens, l)).keys()), "(all negative: no resonance on regular solutions)")
# Runge-Lenz: 1/2(p x L - L x p) = -x Lap + (theta + 1) grad.  On psi = g(r) h (h in H_l), with x_k h = h+ + r^2 d_k h/(2l+1):
# coefficient of d_k h and of h+ in  A psi  versus  l Pi_-(grad - Z xhat/l) psi + (l+1) Pi_+(-grad - Z xhat/(l+1)) psi
g = sp.Function("g")(r)
gpp = -(2*l+2)*sp.diff(g, r)/r - 2*(Z/r + E)*g        # radial equation
gm = sp.diff(g, r)*r/(2*l+1) + g; gp = sp.diff(g, r)/r    # grad(g h) = gm d_k h + gp h+
th = lambda f, deg: r*sp.diff(f, r) + deg*f
A_m = th(gm, l-1) + gm + (Z/r + 2*E)*g*r**2/(2*l+1)   # -x Lap psi = 2 (Z/r + E) x psi, minus Z xhat psi
A_p = th(gp, l+1) + gp + (Z/r + 2*E)*g
R_m = l*gm - Z*r*g/(2*l+1); R_p = -(l+1)*gp - Z*g/r
sub = lambda e: sp.simplify(e.subs(sp.Derivative(g, (r, 2)), gpp))
print("Runge-Lenz A psi_l = l grad_Phi psi_l + gamma_l (l+1)/(2l+1) K_Phi psi_l, generic solution, symbolic l:", sub(A_m - R_m) == 0, sub(A_p - R_p) == 0)

# ---- two nuclei: transmutation coefficients c_j^(m)(l), recursion of the README
def trans(lv, mmax, J, Zc):
    cc = {}
    for m in range(mmax + 1):
        for j in range(J + 1):
            if j == 0: cc[(m, 0)] = sp.Integer(1); continue
            rhs = (2*m*(2*m+2*lv+1)*cc[(m-1, j)] if m else 0) - 2*Zc*cc[(m, j-1)]
            cc[(m, j)] = sp.cancel(rhs/((2*m+j)*(2*m+j+2*lv+1)))
    return cc
Za, Zb = sp.symbols("Z1 Z2")
DEG = 6
def dress(lv):  # Phi(seed) for seed = 1 (lv = 0) or q1.q2 (lv = 1), truncated at total degree DEG, lam = 0
    n = 2*lv
    c1, c2 = trans(lv, DEG, DEG, Za), trans(lv, DEG, DEG, Zb)
    ang = C**lv
    out = 0
    for m in range((DEG - n)//2 + 1):          # Phi_E: (-E/2)^m rho^(2m)/(m! (n+3)_m)
        co = (-E/2)**m/(sp.factorial(m)*sp.rf(n+3, m))
        for a in range(m + 1):                 # rho^(2m) = sum binom r1^(2a) r2^(2m-2a)
            for j1 in range(DEG + 1):
                for j2 in range(DEG + 1):
                    if 2*m + j1 + j2 + n <= DEG:
                        out += co*sp.binomial(m, a)*c1[(a, j1)]*c2[(m-a, j2)]*r1**(2*a+j1)*r2**(2*(m-a)+j2)*ang
    return sp.expand(out)
for lv, nm in ((0, "1"), (1, "q1.q2")):
    psi = dress(lv)
    res = sp.expand(-lapS(psi)/2 + (-Za/r1 - Zb/r2 - E)*psi)
    # residual must be of total degree > DEG - 2 only (truncation)
    t = sp.Symbol("t")
    low = sp.series(sp.expand(res.subs({r1: t*r1, r2: t*r2, r12: t*r12}, simultaneous=True)), t, 0, DEG - 1).removeO()
    print(f"two nuclei (lam = 0), seed {nm}: (Phi1 x Phi2) Phi_E seed solves H psi = 0 through degree {DEG}, no logs:", sp.simplify(low) == 0)
print("   solvability: divisor (2m+j)(2m+j+2l+1) vanishes only at m = j = 0 (normalization) -> recursion never resonant")
