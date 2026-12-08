"""(d) R2 tables recomputed with aud_core (independent integrator), compared with ../out_dressing.txt; controls."""
import re, sympy as sp, mpmath as mp
from aud_core import *
Z1, Z2, lam, E = sp.symbols("Z1 Z2 lam E")
CPL = {"Z1": Z1, "Z2": Z2, "lam": lam}
one, zer = sp.Integer(1), sp.Integer(0)
seeds = [("1", "S", 0, one), ("q2", "P", 1, (zer, one)), ("q1", "P", 1, (one, zer)), ("q1.q2", "S", 2, sp.expand(C)), ("r1^2-r2^2", "S", 2, r1**2 - r2**2)]
# README tables, parsed from the audited output (only for the comparison)
txt = open("../out_dressing.txt").read()
blocks = re.split(r"=== sector", txt)[1:]
readme = {}
for b in blocks:
    name = re.search(r"h = (\S+) \(degree", b).group(1)
    line = re.search(r"R2 h = coefficient of rho\^\d ln rho = (.*)", b).group(1)
    readme[name] = sp.sympify(line, locals={"r1": r1, "r2": r2, "r12": r12, "Z1": Z1, "Z2": Z2, "lam": lam})
store = {}
for name, sec, n, h in seeds:
    res, u1 = R2pairs(h, sec, n)
    store[name] = (res, u1)
    tot = None
    for (a, b), v in res.items():
        nz = not zero(v)
        print(f"seed {name:10s} pair {a+' '+b:8s}: residue {'NONZERO' if nz else 'zero'}")
        if a == "E":
            assert not nz; continue
        assert nz == ({a, b} in ({"Z1", "lam"}, {"Z2", "lam"})), "unexpected resonance pattern"
        tot = smul(CPL[a] * CPL[b], v) if tot is None else sadd(tot, smul(CPL[a] * CPL[b], v))
    same = zero(sadd(tot, smul(-1, readme[name])))
    print(f"   => only Z1 lam, Z2 lam resonate; R2 h equals README/out_dressing.txt exactly: {same}")
    store[name] += (tot,)
R21 = store["1"][2]
print("R2 1 =", sp.factor(R21))
print("R2 1 == -lam(pi-2)/(3pi) [(Z1+Z2) q1.q2 - (Z1-Z2)(r1^2-r2^2)/2]:",
      zero(R21 + lam*(sp.pi-2)/(3*sp.pi)*((Z1+Z2)*C - (Z1-Z2)*(r1**2-r2**2)/2)))
# numerical spot check without any of the exact machinery: Pi_2[2(v_Z1 u_lam + v_lam u_Z1)]/8 on q1.q2
mp.mp.dps = 20
def quad(fn): return mp.quad(lambda ph, t: fn(mp.cos(ph), mp.sin(ph), mp.sqrt(1 - mp.sin(2*ph)*t))*(mp.sin(2*ph)/2)**2, [0, mp.pi/4, mp.pi/2], [-1, 1])
c = lambda a, b, d: (a*a + b*b - d*d)/2
num = quad(lambda a, b, d: 2*(-1/a*d/2 + 1/d*(-a))*c(a, b, d)) / quad(lambda a, b, d: c(a, b, d)**2) / 8
print("quadrature: coefficient of q1.q2 in the Z1 lam residue of seed 1 =", mp.nstr(num, 15), " exact (2-pi)/(3pi) =", mp.nstr((2-mp.pi)/(3*mp.pi), 15))

# ---- control that must fail: two centres at a general angle chi (potentials -1/|q_a|, -1/|q_b|, q_b = cos chi q1 + sin chi q2)
# N = 0 is claimed for chi = 0 (one centre) and chi = pi/2 (commuting centres); helium's r1-r12 pair is chi = 3pi/4
# (r12 = sqrt2 |q_b|).  For generic chi the pair residue on seed 1 must NOT vanish.
print("\ncontrol: pair residue of two centres at angle chi (seed 1), components on q1.q2 and r1^2 - r2^2")
def pairres(chi):
    cs, sn = mp.cos(chi), mp.sin(chi)
    def qb(a, b, d): return mp.sqrt(abs(cs*cs*a*a + sn*sn*b*b + 2*cs*sn*c(a, b, d)))
    src = lambda a, b, d: 2*(qb(a, b, d)/a + a/qb(a, b, d))      # 2 (v_a u_b + v_b u_a), u = -|q|, v = -1/|q|
    n1 = quad(lambda a, b, d: src(a, b, d)*c(a, b, d)) / quad(lambda a, b, d: c(a, b, d)**2) / 8
    n2 = quad(lambda a, b, d: src(a, b, d)*(a*a - b*b)) / quad(lambda a, b, d: (a*a - b*b)**2) / 8
    return n1, n2
mp.mp.dps = 15
for lbl, chi in (("0 (same centre)", mp.mpf(0)), ("pi/2 (commuting)", mp.pi/2), ("pi/6", mp.pi/6), ("pi/3", mp.pi/3), ("3pi/4 (r1, r12)", 3*mp.pi/4)):
    n1, n2 = pairres(chi)
    print(f"   chi = {lbl:18s}: {mp.nstr(n1, 12):>18s} {mp.nstr(n2, 12):>18s}")
print("   helium value at 3pi/4 expected: -(1/sqrt2)... compare (pi-2)/(3pi) = ", mp.nstr((mp.pi-2)/(3*mp.pi), 12), ", (pi-2)/(6pi) =", mp.nstr((mp.pi-2)/(6*mp.pi), 12))
import pickle
pickle.dump({k: (v[0], v[1], v[2]) for k, v in store.items()}, open("a2_store.pkl", "wb"))
