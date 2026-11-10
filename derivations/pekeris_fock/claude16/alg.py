# Algebraic (word-weight 0) part of the classical part D of psi30, by Z^j; and V_c * D_alg^(j) in the basis of closed sources.
#   uv run --with sympy python alg.py
import sympy as sp, sys
sys.path.insert(0, '../claude14')
sg, xi, d, h0, PI, L2, GC, Z = sp.symbols('sigma xi d h0 PI L2 GC Z')
s, v = sp.symbols('s v')   # s = sin(alpha), v = 1 - xi^2
def K(m, d, s, x, h):
    for _ in range(m % 4):
        d, s = -s, d
    return Z*(d*(-9*s**2+6*s*x+8*x**2-8)-h*(5-2*x**2))/(144*PI) - Z**2*5*(x**2-1)*(d+h)/(32*PI)
def Ncoef(m, d, s, x, h):
    nu = x**2-s**2 if m in (0, 2) else (9*s**2+x**2-2-8*s*h if m == 1 else 9*s**2+x**2-2+8*s*h)
    return d*nu/(36*PI)
def elam(d, s, x, h):
    return Z*(7*s*d*h+9*s**3+8*s*x**2-26*s+10*x**3-12*x)/72 + Z**2*s*(137*d*h+64*s**2-154*x**2+26)/288
x = xi
Lq = PI*L2/8 + GC/2
alg = 0
for sign in (1, -1):
    h = sign*h0
    kk = lambda m: K(m, d, sg, x, h) + Z**2*Ncoef(m, d, sg, x, h)
    alg += 4*(kk(1)-kk(-1))*Lq + elam(d, sg, x, h)*L2
# zonal dilogs: L(alpha/2) -> Lq + ..., L((pi-alpha)/2) -> Lq + ...;  r1 + r2 = sigma, r1^3 + r2^3 = sigma (3 - sigma^2)/2 ... (r1 r2 = (sigma^2-1)/2)
r1, r2 = sp.symbols('r1 r2')
A12 = 2*Z**2/(9*PI)*(r2*(8*r2**2+x**2-5) + r1*(8*r1**2+x**2-5))
A12 = sp.expand(A12).subs({r1**3: sp.Symbol('c3')-r2**3})
A12 = sp.expand(2*Z**2/(9*PI)*(8*(sg*(3-sg**2)/2) + (x**2-5)*sg))      # r1^3 + r2^3 = sigma(3 - sigma^2)/2
alg += A12*Lq
e0 = x*(3-2*x**2)/72
e1 = -x*(5*x**2-6)*(L2+4*GC/PI)/72 - PI*x*(1-x**2)/36 + x*(91*x**2-106)/(144*PI) + (4*sg**3+4*sg**2*x-32*sg*x**2+4*sg-27*x**3+26*x)/288
e2 = -sg*(1-x**2)*(L2+4*GC/PI)/12 + 53*sg*(1-x**2)/(72*PI) + PI*(16*sg**3-4*sg*x**2-28*sg-45*x**3+45*x)/576 - (503*sg**3-375*sg**2*x+384*sg*x**2-1212*sg-656*x**3+960*x)/864
e3 = -sg*(5*sg**2-3)/36
alg += e0 + Z*e1 + Z**2*e2 + Z**3*e3
alg = sp.expand(alg.subs(d**2, 2-sg**2))
assert not alg.has(d) and not alg.has(h0), alg
# basis: V0 * sigma^a xi^b and V1 * sigma^a xi^b in terms of named sources
T1, T2, T3, T4, T5, ONE, V, S, IS, VS, SV = sp.symbols('T1 T2 T3 T4 T5 ONE V S IS VS SV')  # IS = 1/s, VS = v/s
V0map = {(1, 0): T1, (3, 0): T1+T2, (1, 2): T5, (0, 1): ONE, (0, 3): ONE-V, (2, 1): ONE+S}
V1map = {(1, 0): 2*IS+2*ONE, (3, 0): 2*IS+4*ONE+2*S, (1, 2): 2*IS+2*ONE-2*VS-2*V, (0, 1): T3, (0, 3): T4, (2, 1): T3+2*T5}
out = {}
for j in (0, 1, 2, 3):
    cj = sp.Poly(sp.expand(alg.coeff(Z, j)), sg, xi)
    for name, mp_ in (('V0', V0map), ('V1', V1map)):
        e = 0
        for (a, b), c in cj.terms():
            e += c*mp_[(a, b)]
        out[(name, j)] = sp.collect(sp.expand(e), [T1, T2, T3, T4, T5, ONE, V, S, IS, VS])
        print(name, j, ':', out[(name, j)])
    print('D_alg^(%d) =' % j, sp.collect(sp.expand(alg.coeff(Z, j)), [sg, xi]))
import pickle
pickle.dump({k: sp.srepr(e) for k, e in out.items()}, open('alg.pkl', 'wb'))
