"""Audit of Theorem 1: remaining identities (own derivations).
(1) B1 identities for a top symbol that is NOT shear invariant (generic free integral + k (T-E)); Ya != 0 there;
(2) the fibre line in B2: disc_gamma |l1 - gamma pi|^2 = -4 a (L.p2)^2, a function of (p, L);
(3) polynomial section L -> p(L) in M_E of p -> L(q,p) at a fixed rational q; kernel Gram determinant = rho^2 |q1 x q2|^2;
(4) (p, L): shell -> M_E x C^3 is dominant (rank 8) -> P(L) in (T-E) only if P = 0; no relation among L1, L2, L3;
(5) top-degree symbol of products of L-hat: star product L_i * L_j = L_i L_j + (degree <= 1)."""
import sympy as sp, random, itertools
from sympy import Rational as Q, I
random.seed(11)
q1 = sp.Matrix(sp.symbols('x1:4')); q2 = sp.Matrix(sp.symbols('y1:4'))
p1 = sp.Matrix(sp.symbols('k1:4')); p2 = sp.Matrix(sp.symbols('l1:4'))
qs = list(q1) + list(q2); ps = list(p1) + list(p2); E = sp.Symbol('E')
T = (p1.dot(p1) + p2.dot(p2)) / 2; Lv = q1.cross(p1) + q2.cross(p2)
D = lambda A: sum(ps[j] * sp.diff(A, qs[j]) for j in range(6))
PB = lambda A, B: sum(sp.diff(A, ps[j]) * sp.diff(B, qs[j]) - sp.diff(A, qs[j]) * sp.diff(B, ps[j]) for j in range(6))
a = p1.dot(p1); B1 = q1.dot(p1); Q1 = q1.dot(q1); l1 = q1.cross(p1); pi = p1.cross(p2)
def rpt():
    pt = {s: Q(random.randint(-7, 7), random.randint(1, 4)) for s in qs + ps}; pt[E] = T.subs(pt); return pt
def zero_on_shell(e, n=3): return all(sp.nsimplify(e.subs(rpt())) == 0 for _ in range(n))

# (1)
Mij = lambda i, j: qs[i] * ps[j] - qs[j] * ps[i]
s_free = Mij(0, 3) * ps[1] + Mij(1, 5) * Mij(2, 4) + 2 * Mij(0, 1) * ps[4]**2 + ps[0] * ps[5]
kk = q1[0] * q2[1] * p1[2] + q1[2]**2 * p2[0] * p1[1] + q2[2] / (1 + q1[1]**2)
s0 = s_free + kk * (T - E)
print('(1) D(free part) = 0:', sp.expand(D(s_free)) == 0)
m = D(kk); Y = lambda G: PB(s0, G); Ya = Y(a)
tau = (Y(B1) - (B1 / a) * Ya) / a; P = Y(Q1) - tau * D(Q1)
print('    Ya on shell nonzero (not shear invariant):', not zero_on_shell(Ya))
print('    D(Ya) = 0 on shell:', zero_on_shell(D(Ya)), '; D tau = m on shell:', zero_on_shell(D(tau) - m))
print('    D^2 P = 2 Ya on shell:', zero_on_shell(D(D(P)) - 2 * Ya), '; D^3 P = 0 on shell:', zero_on_shell(D(D(D(P)))))
print('    Y(T-E) = 0 on shell (Y tangent to the shell):', zero_on_shell(Y(T - E)))
v = p1 - p2; qq = q1 - q2; Bv = qq.dot(v); Qv = qq.dot(qq); av = v.dot(v)
tau2 = (Y(Bv) - (Bv / av) * Y(av)) / av; P2 = Y(Qv) - tau2 * D(Qv)
print('    pair: D tau = m:', zero_on_shell(D(tau2) - m), '; D^2 P = 2 Y|v|^2:', zero_on_shell(D(D(P2)) - 2 * Y(av)))

# (2)
g = sp.Symbol('gamma')
quad = sp.Poly(sp.expand((l1 - g * pi).dot(l1 - g * pi)), g)
disc = sp.expand(quad.coeff_monomial(g)**2 - 4 * quad.coeff_monomial(g**2) * quad.coeff_monomial(1))
print('(2) disc_gamma |l1 - gamma pi|^2 + 4 a (L.p2)^2 == 0:', sp.expand(disc + 4 * a * Lv.dot(p2)**2) == 0,
      '; leading coefficient = pi.pi:', sp.expand(quad.coeff_monomial(g**2) - pi.dot(pi)) == 0)
print('    shear (p2,p1) moves l1 by:', sp.simplify((q1 + g * p2).cross(p1) - l1 + g * pi).T, '(= l1 - gamma pi + ... zero means l1 -> l1 - gamma pi)')

# (3)
al, ga, be = sp.symbols('al ga be')
Kvec = sp.Matrix(list(al * q1 + ga * q2) + list(ga * q1 + be * q2))
G3 = sp.Matrix(3, 3, lambda i, j: sp.diff(sp.expand(Kvec.dot(Kvec)), [al, ga, be][i], [al, ga, be][j]) / 2)
print('(3) kernel of p -> L(q,p) is {(al q1 + ga q2, ga q1 + be q2)}:', sp.simplify(q1.cross(sp.Matrix(Kvec[:3])) + q2.cross(sp.Matrix(Kvec[3:]))) == sp.zeros(3, 1))
c12 = q1.dot(q2); Q2 = q2.dot(q2)
print('    Gram determinant of the kinetic form on the kernel = rho^2 |q1 x q2|^2:', sp.expand(G3.det() - (Q1 + Q2) * (Q1 * Q2 - c12**2)) == 0)
for Eval, lab in [(Q(7, 2), 'E = 7/2'), (0, 'E = 0')]:
    qn = {s: Q(random.randint(-5, 5), random.randint(1, 3)) for s in qs}
    A = sp.Matrix([[sp.diff(Lv[i], s) for s in ps] for i in range(3)]).subs(qn)            # 3x6, L = A p
    Kb = [Kvec.subs(qn).subs({al: 1, ga: 0, be: 0}), Kvec.subs(qn).subs({al: 0, ga: 1, be: 0}), Kvec.subs(qn).subs({al: 0, ga: 0, be: 1})]
    Kmat = sp.Matrix.hstack(*Kb)
    # sigma(L) in K-perp:  p = A^T w with A A^T w = L   (K-perp = row space of A, since K = ker A)
    Ls = sp.Matrix(sp.symbols('L1:4')); sig = A.T * (A * A.T).inv() * Ls
    Gk = Kmat.T * Kmat
    # isotropic pair in K: n0 with n0.n0 = 0 and n1 with n1.n1 = 0, n0.n1 = 1  -> n(L) = n0 + (2E - |sigma|^2)/2 * n1
    # over Q: use instead an orthogonal pair e0, e1 of K with norms N0, N1: n = x e0 + y e1, x = (1 + s/(4 N0... )) ; use
    # the identity  ((s + c)/2c')^2 ... simpler: n = ((s/N0 + 1)/2) e0 + ((s/N0 - 1)/2) * i*sqrt(N0/N1) e1  needs a root;
    # so verify the rational version n = e0*(1 + s/(4... ) with a hyperbolic pair built over Q(i, sqrt): do it symbolically
    e0 = Kb[0]; e1 = Kb[1] - (Kb[1].dot(e0) / e0.dot(e0)) * e0; N0 = e0.dot(e0); N1 = e1.dot(e1)
    rt = sp.sqrt(-N0 / N1)                               # constant (depends on q only)
    n0 = e0 + rt * e1                                    # isotropic
    n1 = (e0 - rt * e1) / (2 * N0)                       # isotropic, n0.n1 = 1
    s = 2 * Eval - sig.dot(sig)
    pL = sig + n0 + (s / 2) * n1                         # polynomial (quadratic) in L
    okL = sp.simplify(A * pL - Ls) == sp.zeros(3, 1)
    okT = sp.simplify(sp.expand(pL.dot(pL)) - 2 * Eval) == 0
    print(f'    {lab}: section p(L) = sigma(L) + n0 + (E - |sigma(L)|^2/2) n1, polynomial in L: L(q,p(L)) = L: {okL}; p(L).p(L) = 2E: {okT}')

# (4)
F = list(ps) + list(Lv)
Jm = sp.Matrix([[sp.diff(fn, s) for s in qs + ps] for fn in F])
pt = rpt()
gradT = sp.Matrix([[sp.diff(T, s) for s in qs + ps]]).subs(pt)
tang = gradT.nullspace()                                   # tangent space of the shell at the point
Jt = Jm.subs(pt) * sp.Matrix.hstack(*tang)
print('(4) rank of d(p, L) on the tangent space of the shell at a rational point:', Jt.rank(), '(dim M_E x C^3 = 8)')

# (5)
def star(A, B, order=2):
    out = 0
    for gm in itertools.product(range(order + 1), repeat=6):
        if sum(gm) > order: continue
        dA, dB = A, B
        for j in range(6):
            if gm[j]: dA = sp.diff(dA, ps[j], gm[j]); dB = sp.diff(dB, qs[j], gm[j])
        if dA == 0: continue
        out += (-I)**sum(gm) / sp.prod([sp.factorial(j) for j in gm]) * dA * dB
    return sp.expand(out)
low = sp.expand(star(Lv[0], Lv[1]) - Lv[0] * Lv[1])
print('(5) L1 * L2 - L1 L2 =', low, ' (homogeneous of degree 1 in q; the degree-2 part is the product)')
print('    [L1, L2] = i L3:', sp.expand(star(Lv[0], Lv[1]) - star(Lv[1], Lv[0]) - I * Lv[2]) == 0)
