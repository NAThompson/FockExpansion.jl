"""What the ladder gives beyond the repo's exported functions at no new cost: sub-leading logs
psi_(2p+1,p) = Phi^1(R2^p 1)/p!  (ring closed forms).  Example p = 2: psi52 = Phi^1(psi42), checked against the
recursion equation  Lap(psi52) = 2 V psi42  (degree 5, top log level; psi32 = 0).  Z1 = Z2 = Z, lam = 1."""
import sympy as sp
from aud_core import *
Z = sp.Symbol("Z"); pi = sp.pi
psi42 = (pi - 2) * (5 * pi - 14) / (180 * pi**2) * Z**2 * (RHO2**2 - 8 * (r1**2 * r2**2 - C**2))
u = phi1(sp.expand(psi42), "S", 4)
psi52 = sp.expand(Z * u["Z1"] + Z * u["Z2"] + u["lam"])
V = -Z / r1 - Z / r2 + 1 / r12
print("psi52 = Phi^1(psi42) =", sp.factor(psi52.coeff(Z, 3)), "* Z^3  +", sp.factor(psi52.coeff(Z, 2)), "* Z^2")
print("recursion at (k, p) = (5, 2):  Lap psi52 = 2 V psi42:", zero(lapS(psi52) - 2 * V * psi42))
