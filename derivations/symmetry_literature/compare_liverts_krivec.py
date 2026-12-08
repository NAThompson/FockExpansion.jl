"""Compare the leading logs of ../symmetry_dressing with Liverts-Krivec, Atoms 10 (2022) 135,
arXiv:2209.09053 (equation numbers of the arXiv version), at R = 1.

psi21 (10), psi42 (12)-(13), psi63 (106),(118)-(119), psi84 (146),(157)-(158): exact arithmetic in Q(pi)
at rational points of the (alpha, theta) domain.  psi52 (18),(35),(46),(53)-(54),(88)-(90): mpmath, 30 digits.
Run: ~/.venvs/sao/bin/python compare_liverts_krivec.py
"""
import os, re
import sympy as sp
import mpmath as mp
from sympy import pi, sqrt, legendre, Rational as Q

Z, r1, r2, r12, s, c, ct = sp.symbols('Z r1 r2 r12 s c ct')   # s = sin(alpha/2), c = cos(alpha/2), ct = cos(theta)
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, '..', 'symmetry_dressing', 'out_leading_logs.txt')).read()
ours = {(int(m.group(1)), int(m.group(2))): sp.sympify(m.group(3), locals={'Z': Z, 'r1': r1, 'r2': r2, 'r12': r12})
        for m in re.finditer(r'psi_\((\d),(\d)\) = (.*)', src)}

sa, ca = 2*s*c, c**2 - s**2                      # sin(alpha), cos(alpha)
cos2a, cos4a = 2*ca**2 - 1, 2*(2*ca**2 - 1)**2 - 1
sin3a = 3*sa - 4*sa**3
P = lambda l: legendre(l, ct)
pre = (pi - 2)*(5*pi - 14)
p32 = pi**Q(3, 2)
LK = {}
LK[(2, 1)] = -Z*(pi - 2)/(3*pi)*sa*ct
Y40, Y42 = (4*ca**2 - 1)/p32, 2*sqrt(2)*sa**2*P(2)/p32
LK[(4, 2)] = Z**2*pre/(540*sqrt(pi))*(Y40 + sqrt(2)*Y42)
Y61, Y63 = 2*(sa + 3*sin3a)*ct/(p32*sqrt(5)), 8*sa**3*P(3)/(p32*sqrt(5))
a61 = -pre*(32*pi - 97)/(56700*p32*sqrt(5))*Z**3
a63 = -pre*(357*pi - 1112)/(680400*p32*sqrt(5))*Z**3
LK[(6, 3)] = a61*Y61 + a63*Y63
y80 = (2*cos4a + 2*cos2a + 1)/p32
y82 = 2*sqrt(Q(10, 7))*sa**2*(4*cos2a + 3)/p32
y84 = 8*sqrt(Q(2, 7))*sa**4/p32
b80 = (pi*(150339*pi - 927292) + 1430792)/Q(19289340000)
b82 = (pi*(751965*pi - 4654046) + 7200976)/(1928934000*sqrt(70))
b84 = (pi*(3190317*pi - 19828996) + 30802176)/(25719120000*sqrt(14))
LK[(8, 4)] = Z**4*pre/pi**Q(5, 2)*(b80*y80 + b82*y82*P(2) + b84*y84*P(4))

# rational points: (s, c) on the unit circle, cos(theta) rational; only r12^2 occurs in ours
pts = [(Q(2*m, m*m + 1), Q(m*m - 1, m*m + 1), x) for m in (2, 3, 5, 7) for x in (Q(1, 3), Q(-2, 5), Q(7, 9))]
for k in sorted(LK):
    o = ours[k].subs({r1: c, r2: s, r12: sqrt(1 - sa*ct)})
    bad = 0
    for (sv, cv, x) in pts:
        d = sp.expand(sp.simplify((o - LK[k]).subs({s: sv, c: cv, ct: x})))
        bad += d != 0
    print(f'psi_{k}: ours - Liverts-Krivec = 0 exactly at {len(pts) - bad}/{len(pts)} rational points')

# psi52: ours (audit/out_a8_subleading.txt) against (18): -pre/(90 pi^2) (2 f1 + f2) Z^2 + pre/(135 sqrt(pi)) (f3 + sqrt2 f4) Z^3
mp.mp.dps = 30
def ours52(R1, R2, R12):
    pr = (mp.pi - 2)*(5*mp.pi - 14)
    z3 = -pr*(R1 + R2)*(53*R1**4 + 22*R1**3*R2 - 60*R1**2*R12**2 - 102*R1**2*R2**2 + 22*R1*R2**3
                        + 30*R12**4 - 60*R12**2*R2**2 + 53*R2**4)/(8100*mp.pi**2)
    z2 = R12*pr*(75*R1**4 - 115*R1**2*R12**2 + 30*R1**2*R2**2 + 52*R12**4 - 115*R12**2*R2**2 + 75*R2**4)/(16200*mp.pi**2)
    return z2, z3
def lk52(al, th, lmax=4000):
    pr = (mp.pi - 2)*(5*mp.pi - 14)
    x = mp.cos(th); xi = mp.sqrt(1 - mp.sin(al)*x); eta = mp.sqrt(1 + mp.sin(al))
    f1 = -xi*(13*xi**4 - 30*xi**2 + 15)/60
    rho = mp.tan(al/2); rho = min(rho, 1/rho)
    f2 = mp.mpf(0)
    for l in range(lmax):
        chi = rho**l/(rho**2 + 1)**mp.mpf('2.5')*(
            (l - 3)*(2*l - 1)*rho**6/mp.mpf(2*l + 7) + 9*l*rho**4 - 9*(l + 1)*rho**2 - (l + 4)*(2*l + 3)/mp.mpf(2*l - 5))
        f2 += chi*mp.legendre(l, x)/((2*l - 1)*(2*l + 3))
    f2 /= 6
    f3 = -(11*mp.sin(al) + 21*mp.cos(2*al) + 2)*eta/(60*mp.pi**1.5)
    f4 = -mp.sqrt(2)/(6*mp.pi**1.5)*mp.sin(al)**2*eta*(3*x*x - 1)/2
    closed = xi*(26*xi**4 - 65*xi**2 + 15 + 30*mp.sin(al)**2)/180
    return -pr/(90*mp.pi**2)*(2*f1 + f2), pr/(135*mp.sqrt(mp.pi))*(f3 + mp.sqrt(2)*f4), f2, closed
for (al, th) in [(0.7, 1.1), (1.9, 2.3), (1.2, 0.4), (2.6, 2.9), (0.3, 1.7)]:
    R1, R2 = mp.cos(al/2), mp.sin(al/2); R12 = mp.sqrt(1 - mp.sin(al)*mp.cos(th))
    o2, o3 = ours52(R1, R2, R12); l2, l3, f2, cl = lk52(mp.mpf(al), mp.mpf(th))
    print(f'psi52 at (alpha, theta) = ({al}, {th}): Z^3 part diff {mp.nstr(o3 - l3, 3)}, Z^2 part diff {mp.nstr(o2 - l2, 3)},'
          f' f2(series) - f2(closed) = {mp.nstr(f2 - cl, 3)}')
