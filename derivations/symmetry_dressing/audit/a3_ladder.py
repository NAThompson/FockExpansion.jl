"""(c) The ladder against the repo's closed forms (src/FockExpansion.jl, src/fourth_order.jl), Z1 = Z2 = Z, lam = 1.
Repo conventions at rho = 1: xi = r12, sigma = r1 + r2, v = 2 q1.q2, s = sin(alpha) = 2 r1 r2,
Y40 = 4 (r1^2 - r2^2)^2 - 1, Y42 = 6 (q1.q2)^2 - 2 r1^2 r2^2.  Everything homogenized.
"""
import pickle, sympy as sp
from aud_core import *
Z1, Z2, lam, E = sp.symbols("Z1 Z2 lam E")
Z = sp.Symbol("Z"); pi = sp.pi
store = pickle.load(open("a2_store.pkl", "rb"))
eq = {Z1: Z, Z2: Z, lam: 1}
rho = sp.sqrt(RHO2)
v = 2 * C; xi = r12; sg = r1 + r2
Y40 = 4 * (r1**2 - r2**2) ** 2 - RHO2**2
Y42 = 6 * C**2 - 2 * r1**2 * r2**2
V = -Z / r1 - Z / r2 + 1 / r12

# repo closed forms
psi21_repo = -Z * (pi - 2) * v / (3 * pi)
psi31_repo = Z * (pi - 2) * xi * (5 * xi**2 - 6 * RHO2) / (36 * pi) + Z**2 * (pi - 2) * sg * v / (6 * pi)
psi42_repo = (pi - 2) * (5 * pi - 14) / (180 * pi**2) * Z**2 * (RHO2**2 - 8 * (r1**2 * r2**2 - C**2))
z1 = (pi - 2) / (2880 * pi) * (3 * (32 * E - 15) * RHO2**2 - 8 * (12 * E - 5) * xi**2 * RHO2)
z3 = -(pi - 2) / (120 * pi) * (4 * RHO2 + 10 * r1 * r2) * v

# ladder
R21 = sp.expand(store["1"][2].subs(eq))
print("psi21 = R2 1                      == repo psi21:", zero(R21 - psi21_repo))
u = phi1(R21, "S", 2)
psi31 = sp.expand(Z * u["Z1"] + Z * u["Z2"] + u["lam"])
print("psi31 = Phi^1(R2 1)               == repo psi31:", zero(psi31 - psi31_repo))
c2 = sp.simplify(R21 / C)
R2C = sp.expand(store["q1.q2"][2].subs(eq))
psi42 = sp.expand(c2 * R2C / 2)
print("psi42 = R2 R2 1 / 2               == repo psi42 (Abbott-Maslen / Liverts-Barnea form):", zero(psi42 - psi42_repo))
print("   control, 5pi-14 -> 5pi-13 (must be False):", zero(psi42 - psi42_repo.subs(14, 13)))

# psi41, non-harmonic part: the ladder's equation is  Lap u + 24 psi42/rho^2 = 2 V psi31 - 2 E psi21  (u of degree 4)
rhs = sp.expand(2 * V * psi31 - 2 * E * R21 - 24 * psi42 / RHO2)
def coeffZ(e, k): return sp.expand(e).coeff(Z, k)
print("psi41: repo Z^1 part z1 solves the ladder equation:", sp.simplify(lapS(z1) - coeffZ(rhs, 1)) == 0)
print("psi41: repo Z^3 part z3 solves the ladder equation:", sp.simplify(lapS(z3) - coeffZ(rhs, 3)) == 0)
print("   control, z3 with 4+5s -> 4+6s (must be False):", sp.simplify(lapS(z3.subs(10, 12)) - coeffZ(rhs, 3)) == 0)
open("a3_rhs_Z2.txt", "w").write(str(coeffZ(rhs, 2)))   # source for the Z^2 part, used by the Julia check of psi41_z2

# psi41, harmonic part.  Ladder: psi41[h] = psi40[N_H h], N_H h = R2 1 + c2 R2(q1.q2) + N4 1 + ...
#  (i) a21 term = c2-term: needs only R2.  repo: -Z (5pi-14) a21/(90 pi) (Y40 + 4 Y42), with psi20 = ... + a21 v, i.e. c2 = 2 a21
a21 = sp.Symbol("a21")
lad = sp.expand(2 * a21 * R2C)
rep = -Z * (5 * pi - 14) * a21 / (90 * pi) * (Y40 + 4 * Y42)
print("psi41 harmonic part, a21 term: c2 R2(q1.q2) == repo:", zero(lad - rep))
#  (ii) E term = N4 1 (E part): NOT obtainable from R2; needs the k = 4 solvability of the log-free level, i.e. the
#       ordinary recursion one order further.  Done here exactly (ring functions suffice for the E-linear part).
u1 = -Z * (r1 + r2) + r12 / 2
basis4 = harmonic_basis("S", 4)
# E-linear part of psi30: Lap t3 = 2 V (-E rho^2/6) - 2 E u1, per coupling: radical x quadratic polynomial
t3 = 0
for key, cpl in (("Z1", Z), ("Z2", Z), ("lam", 1)):
    tgt = 2 * POT[key] * (-RHO2 / 6) - 2 * {"Z1": -r1, "Z2": -r2, "lam": r12 / 2}[key]
    s = solve_poisson(RAD[key], "S", 2, tgt)
    assert s is not None
    t3 += cpl * s
print("   E-linear part of psi30 / E =", sp.factor(t3))
src = sp.expand(2 * V * t3 + 2 * V * u1 / 10)     # 12 Pi_4 psi41^(E) = Pi_4[2 V t3] + Pi_4[2 V u1]/10
co = [sp.simplify(x / 12) for x in project(src, basis4)]
P4 = sp.expand(comb(co, basis4))
print("   Pi_4 psi41, E-linear part, from the recursion =", sp.factor(P4))
repoE = Z * (3 * pi - 8) / (540 * pi) * (Y40 + 4 * Y42)
# the repo's non-harmonic E piece Z E (pi-2)/(30 pi) rho^2 (rho^2 - xi^2) is rho^2 x (degree-2 harmonic): no H_4 component
print("   == repo E coefficient Z (3pi-8)/(540 pi) (Y40 + 4 Y42):", zero(P4 - repoE))
print("   control 3pi-8 -> 3pi-7 (must be False):", zero(P4 - repoE.subs(8, 7)))
