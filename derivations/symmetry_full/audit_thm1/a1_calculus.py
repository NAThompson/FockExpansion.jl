"""Audit of Theorem 1, Step A (own derivation, not checks.py).
(1) graded equations of HS = RH with the README sign conventions, by a weighted star product;
(2) end-to-end sign test on the quantum Runge-Lenz operator (Z1 only);
(3) the five radicands are distinct irreducible polynomials (group (Z2)^5);
(4) simple, pairwise distinct roots on a shell orbit, E != 0 and E = 0 (exact, Gaussian rationals)."""
import sympy as sp, itertools, random
from sympy import I, Rational as Q

# ---------- (1) graded equations, n = 2 variables, generic coefficient functions ----------
n = 2
q = sp.symbols('q1:3'); p = sp.symbols('p1:3'); eps = sp.Symbol('eps'); E = sp.Symbol('E')
def star(A, B, order=4):
    """A∘B = sum_γ (-i)^|γ|/γ! ∂_p^γ A ∂_q^γ B ; each q-derivative carries one power of eps."""
    out = 0
    for g in itertools.product(range(order + 1), repeat=n):
        if sum(g) > order: continue
        dA, dB = A, B
        for k in range(n):
            if g[k]:
                dA = sp.diff(dA, p[k], g[k]); dB = sp.diff(dB, q[k], g[k])
        if dA == 0: continue
        out += (-I * eps) ** sum(g) / sp.prod([sp.factorial(k) for k in g]) * dA * dB
    return sp.expand(out)
T = sum(x**2 for x in p) / 2
V = sp.Function('V')(*q)
def gen(name, deg=2):
    """generic polynomial in p of degree <= deg with function coefficients"""
    s = 0
    for a in itertools.product(range(deg + 1), repeat=n):
        if sum(a) <= deg:
            s += sp.Function(f'{name}_{a[0]}{a[1]}')(*q) * p[0]**a[0] * p[1]**a[1]
    return s
s0, s1, s2 = gen('s0'), gen('s1'), gen('s2'); r0, r1_, r2_ = gen('r0'), gen('r1'), gen('r2')
h = T - E + eps * V                       # V has degree -1
S = s0 + eps * s1 + eps**2 * s2; R = r0 + eps * r1_ + eps**2 * r2_
diff = sp.expand(star(h, S) - star(R, h))
D = lambda A: sum(p[k] * sp.diff(A, q[k]) for k in range(n))
PB = lambda A, B: sum(sp.diff(A, p[k]) * sp.diff(B, q[k]) - sp.diff(A, q[k]) * sp.diff(B, p[k]) for k in range(n))
Lap = lambda A: sum(sp.diff(A, q[k], 2) for k in range(n))
c0 = diff.coeff(eps, 0); c1 = diff.coeff(eps, 1); c2 = diff.coeff(eps, 2)
print('(1a) degree d   : HS-RH = (T-E)(s0 - rho0):', sp.expand(c0 - (T - E) * (s0 - r0)) == 0)
# impose rho0 = s0
c1 = sp.expand(c1.subs({sp.Function(f'r0_{a}{b}')(*q): sp.Function(f's0_{a}{b}')(*q) for a in range(3) for b in range(3)}).doit())
m = I * (r1_ - s1)
print('(1b) degree d-1 : -i*D s0 - (rho1 - s1)(T-E) :', sp.expand(c1 - (-I * D(s0) - (r1_ - s1) * (T - E))) == 0,
      '  => D s0 = m (T-E), m = i(rho1 - s1)')
c2 = sp.expand(c2.subs({sp.Function(f'r0_{a}{b}')(*q): sp.Function(f's0_{a}{b}')(*q) for a in range(3) for b in range(3)}).doit())
rhs = PB(s0, V) + m * V + I / 2 * Lap(s0)
print('(1c) degree d-2 : i*(HS-RH)_{d-2} = D s1 - {s0,V} - mV - (i/2)Δs0 + i(s2-rho2)(T-E):',
      sp.expand(I * c2 - (D(s1) - rhs + I * (s2 - r2_) * (T - E))) == 0)

# ---------- (2) quantum Runge-Lenz, one electron in R^3, exact operator identity + graded parts ----------
x = sp.symbols('x1:4'); k = sp.symbols('k1:4'); Z = sp.Symbol('Z'); r = sp.sqrt(sum(t**2 for t in x))
def star3(A, B, order=3):
    out = 0
    for g in itertools.product(range(order + 1), repeat=3):
        if sum(g) > order: continue
        dA, dB = A, B
        for j in range(3):
            if g[j]: dA = sp.diff(dA, k[j], g[j]); dB = sp.diff(dB, x[j], g[j])
        if dA == 0: continue
        out += (-I) ** sum(g) / sp.prod([sp.factorial(j) for j in g]) * dA * dB
    return out
eps3 = sp.LeviCivita
Lsym = [sum(eps3(a, b, c) * x[b] * k[c] for b in range(3) for c in range(3)) for a in range(3)]
A = []
for a in range(3):
    t = sum(eps3(a, b, c) * (star3(k[b], Lsym[c]) - star3(Lsym[b], k[c])) for b in range(3) for c in range(3)) / 2
    A.append(sp.expand(t) - Z * x[a] / r)
h3 = sum(t**2 for t in k) / 2 - Z / r - E
ok = all(sp.simplify(star3(h3, A[a]) - star3(A[a], h3)) == 0 for a in range(3))
print('(2a) quantum Runge-Lenz commutes with H (symbol calculus, exact):', ok)
D3 = lambda F: sum(k[j] * sp.diff(F, x[j]) for j in range(3))
PB3 = lambda F, G: sum(sp.diff(F, k[j]) * sp.diff(G, x[j]) - sp.diff(F, x[j]) * sp.diff(G, k[j]) for j in range(3))
a_ = 0
s0 = sp.expand(x[a_] * sum(t**2 for t in k) - k[a_] * sum(x[j] * k[j] for j in range(3)))   # degree 1
s1 = sp.expand(A[a_] - s0)                                                                # degree 0
print('     s1 =', s1)
res = sp.simplify(D3(s1) - PB3(s0, -Z / r) - I / 2 * sum(sp.diff(s0, x[j], 2) for j in range(3)))
print('(2b) degree d-2 equation with m = 0 holds for Runge-Lenz, residual:', res)

# ---------- (3) radicands ----------
X = sp.symbols('x1:7'); q1 = sp.Matrix(X[:3]); q2 = sp.Matrix(X[3:])
rad = {'r1^2': q1.dot(q1), 'r2^2': q2.dot(q2), 'r12^2': (q1 - q2).dot(q1 - q2), 'rho^2': q1.dot(q1) + q2.dot(q2),
       '|q1xq2|^2': sp.expand(q1.cross(q2).dot(q1.cross(q2)))}
for nm, f in rad.items():
    fl = sp.factor_list(f, extension=[I])
    print(f'(3) {nm}: factors over Q(i): {[(str(a), b) for a, b in fl[1]]}')
# absolute irreducibility: a quadratic form of rank >= 3 is irreducible over C
for nm in ['r1^2', 'r2^2', 'r12^2', 'rho^2']:
    Hs = sp.hessian(rad[nm], X); print(f'    rank of {nm} as a quadratic form:', Hs.rank())
# |q1xq2|^2 = Gram determinant; restrict to a generic 3-plane through a generic point: a quartic surface;
# absolutely irreducible if a generic plane section is; test irreducibility over several number fields
t = sp.symbols('t1:4')
random.seed(1)
sub = {X[j]: sum(random.randint(-5, 5) * t[i] for i in range(3)) + random.randint(-5, 5) for j in range(6)}
g = sp.expand(rad['|q1xq2|^2'].subs(sub))
for ext in [[I], [sp.sqrt(2)], [sp.sqrt(3), I], [sp.sqrt(5)]]:
    print('    |q1xq2|^2 on a random affine 3-space, #factors over Q', ext, ':', len(sp.factor_list(g, extension=ext)[1]))

# ---------- (4) roots on a generic shell orbit ----------
tt = sp.Symbol('t')
def orbit_test(pvec, qvec, label):
    P1 = sp.Matrix(pvec[:3]); P2 = sp.Matrix(pvec[3:]); Q1 = sp.Matrix(qvec[:3]) + tt * P1; Q2 = sp.Matrix(qvec[3:]) + tt * P2
    Tval = sp.nsimplify(sp.expand((P1.dot(P1) + P2.dot(P2)) / 2))
    polys = {'r1^2': Q1.dot(Q1), 'r2^2': Q2.dot(Q2), 'r12^2': (Q1 - Q2).dot(Q1 - Q2), 'rho^2': Q1.dot(Q1) + Q2.dot(Q2),
             '|q1xq2|^2': Q1.cross(Q2).dot(Q1.cross(Q2))}
    polys = {kk: sp.Poly(sp.expand(v), tt, extension=[I]) for kk, v in polys.items()}
    print(f'(4) {label}: T = {Tval}; degrees in t:', {kk: v.degree() for kk, v in polys.items()})
    prod = 1
    for v in polys.values(): prod = prod * v
    disc = sp.expand(sp.discriminant(prod.as_expr(), tt))
    print('    discriminant of the product of all five (nonzero <=> all roots simple and pairwise distinct):',
          'NONZERO' if disc != 0 else 'ZERO', ' total degree', prod.degree())
random.seed(7)
rq = lambda: Q(random.randint(-9, 9), random.randint(1, 5))
qv = [rq() for _ in range(6)]
orbit_test([rq() for _ in range(6)], qv, 'E != 0 (random rational p)')
# E = 0: isotropic p in C^6: p2 chosen with p2.p2 = -p1.p1 using Gaussian rationals
p1 = [Q(2), Q(-1), Q(3)]                # a = 14
# p2 = (i*sqrt-free): take p2 = (i*u1, i*u2, i*u3) rotated by a complex rotation to be less special
u = sp.Matrix([Q(3), Q(2), Q(1)])       # |u|^2 = 14
# complex rotation with rational Cayley parameters
Kc = sp.Matrix([[0, -Q(1, 3) - I / 2, Q(2, 5)], [Q(1, 3) + I / 2, 0, I / 7], [-Q(2, 5), -I / 7, 0]])
Rot = (sp.eye(3) - Kc).inv() * (sp.eye(3) + Kc)
p2 = (Rot * (I * u)).applyfunc(sp.nsimplify)
assert sp.simplify(sum(c**2 for c in p1) + p2.dot(p2)) == 0
P1 = sp.Matrix(p1)
print('    E = 0 point: a =', P1.dot(P1), ' c =', sp.simplify(P1.dot(p2)), ' |v|^2 =', sp.simplify((P1 - p2).dot(P1 - p2)),
      ' pi.pi =', sp.simplify(P1.cross(p2).dot(P1.cross(p2))))
orbit_test(p1 + list(p2), qv, 'E = 0 (isotropic p over Q(i))')
