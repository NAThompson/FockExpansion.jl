"""Audit of Theorem 2', script D: Lemma P end to end on nontrivial weights.

Take the planar solutions lambda = mu / theta^m of b_weights.py (mu a flat conformal Killing tensor), put
sigma = Y'^{-1} lambda Y, rewrite sigma as a polynomial in the triangle momenta (xx, xy, xz) with coefficients in
Q(i)(x, y, z, w3), and test the twisted equation of c_sector_count.py, which was derived in R^6 without any planar
or Hopf map:      {2T, sigma} + 2 (C' sigma - sigma C) = 0  mod 2T,   exactly.
Then: independence of the solutions (so they span K_k by the upper bound of script C), and the field of coefficients.
"""
import pickle, itertools, random
import sympy as sp

store = pickle.load(open('b_solutions.pkl', 'rb'))
z1, zb1, z2, zb2, a, b = sp.symbols('z1 zb1 z2 zb2 a b')
x, y, z, s = sp.symbols('x y z w3')            # s = w3 = 2 sqrt(xy - z^2)
xx, xy, xz = sp.symbols('xi_x xi_y xi_z')
I = sp.I


def planar(k, m, sign):
    out = []
    for d in store[(k, m, sign)]:
        e = 0
        for (e1, e2, e3, e4, ea, eb), (p, q) in d.items():
            e += sp.Rational(p, q) * z1**e1 * zb1**e2 * z2**e3 * zb2**e4 * a**ea * b**eb
        out.append(e)
    return out


# cone -> xi_w -> triangle momenta
nw = x + y
xi1 = (x * xx - y * xy) / nw
xi2 = z * (xx + xy) / nw + xz / 2
xi3 = s * (xx + xy) / (2 * nw)
xim, xip = xi2 - I * xi3, xi2 + I * xi3        # a^2, -b^2
gauge = {z1: 1, zb1: x, z2: (z + I * s / 2) / x, zb2: z - I * s / 2}    # rotate z1 to 1: invariants only
yfree = (z**2 + s**2 / 4) / x                  # w3^2 = 4(xy - z^2); (x, z, w3) are free coordinates


def to_triangle(expr, k):
    """invariant function on the cone, form of degree 2k in (a, b) -> polynomial in (xx, xy, xz)"""
    P = sp.Poly(sp.expand(expr), a, b)
    out = 0
    for (i, j), c in P.terms():
        assert i + j == 2 * k
        cg = sp.together(c.subs(gauge))
        if i % 2 == 0:
            out += cg * xim**(i // 2) * (-xip)**(j // 2)
        else:
            out += cg * xi1 * xim**((i - 1) // 2) * (-xip)**((j - 1) // 2)
    return out


T2 = 4 * x * xx**2 + 4 * y * xy**2 + (x + y) * xz**2 + 4 * z * xz * (xx + xy)
dsd = {x: 2 * y / s, y: 2 * x / s, z: -4 * z / s}     # d w3 / d(x, y, z)


def du(f, u):
    return sp.diff(f, u) + sp.diff(f, s) * dsd[u]


def bracket(f):
    return sum(sp.diff(T2, X) * du(f, u) - sp.diff(T2, u) * sp.diff(f, X) for X, u in ((xx, x), (xy, y), (xz, z)))


def residual_mod_T(E):
    """E mod 2T: 2T is an irreducible quadric in xi, so E = 0 mod 2T iff E vanishes on the null cone {2T = 0},
    parametrised by xi_w = (ab, (a^2 - b^2)/2, i(a^2 + b^2)/2) and xi_u = sum_a (dw_a/du) xi_w,a.
    Returns the expanded numerator of E on the cone, on w3^2 = 4(xy - z^2) (free coordinates x, z, w3)."""
    c1, c2, c3 = a * b, (a**2 - b**2) / 2, I * (a**2 + b**2) / 2
    cone = {xx: c1 + (2 * y / s) * c3, xy: -c1 + (2 * x / s) * c3, xz: 2 * c2 - (4 * z / s) * c3}
    E = E.subs(cone, simultaneous=True).subs(y, yfree)
    num = sp.fraction(sp.together(E))[0]
    return sp.expand(num)


_chk = sp.expand(sp.fraction(sp.together(T2.subs({xx: a * b + (2 * y / s) * I * (a**2 + b**2) / 2,
       xy: -a * b + (2 * x / s) * I * (a**2 + b**2) / 2, xz: (a**2 - b**2) - (4 * z / s) * I * (a**2 + b**2) / 2},
       simultaneous=True).subs(y, yfree)))[0])
print("2T on the parametrised cone (must be 0):", _chk, flush=True)

CPo = sp.Matrix([[2 * xx, xz], [xz, 2 * xy]])    # D(q1, q2) = (q1, q2) CPo
Ypl = sp.Matrix([[z1, z2], [zb1, zb2]])          # planar frame of P^o, rows = weights +1, -1 (up to constants)

print("=== S -> P^o, k = 1: sigma = Y'^{-1} (lambda_+, lambda_-)^T, lambda_+- of weight +-1 (4 + 4 solutions) ===")
sols = []
for sign, pos in ((+1, 0), (-1, 1)):
    for lam in planar(1, 1, sign):
        vec = sp.Matrix([0, 0])
        vec[pos] = lam
        sig_planar = Ypl.inv() * vec
        sig = sp.Matrix([to_triangle(sp.together(c), 1) for c in sig_planar])
        E = sp.Matrix([bracket(sig[l]) for l in range(2)]) + 2 * CPo * sig
        res = [residual_mod_T(E[l]) for l in range(2)]
        sols.append(sig)
        print("  weight %+d solution: residual of the twisted equation mod T:" % sign, res, flush=True)
def nice(e):
    n_, d_ = sp.fraction(sp.cancel(sp.together(e.subs(y, yfree))))
    return sp.collect(sp.expand(n_), [xx, xy, xz]) / sp.factor(d_)


ex = sols[1].applyfunc(nice)
print("  one solution written out in the free coordinates (x, z, w3) [y = (z^2 + w3^2/4)/x]:")
for l in range(2):
    print("     sigma_%d =" % (l + 1), ex[l])
dens = set()
for sg in sols:
    for e in sg:
        dens.add(sp.factor(sp.fraction(sp.cancel(sp.together(e.subs(y, yfree))))[1]))
print("  denominators of all 8 solutions in (x, z, w3):", dens)
print("  (x^k is a unit of O: x = r1^2;  i.e. coefficients in Q(i)[x, y, z, w3, 1/(x w3)] inside C(x, y, z, w3))")
# independence: evaluate the reduced coefficient vectors at random points
random.seed(1)
rows = []
for sg in sols:
    r = []
    for _ in range(6):
        pt = {x: sp.Rational(random.randint(1, 9), random.randint(1, 5)), z: sp.Rational(random.randint(1, 9), 7),
              s: sp.Rational(random.randint(1, 9), 3)}
        for e in sg:
            ee = sp.Poly(sp.expand(sp.together(e.subs(y, yfree)).subs(pt)), xx, xy, xz)
            r += [ee.coeff_monomial(mn) for mn in (xx, xy, xz)]
    rows.append(r)
print("  rank of the 8 solutions (values of their coefficients at 6 random points):", sp.Matrix(rows).rank())
# parity in w3: does w3 really occur?
pt0 = {x: sp.Rational(3, 2), z: sp.Rational(2, 7), xx: sp.Rational(1, 3), xy: sp.Rational(5, 2), xz: sp.Rational(-4, 5)}
odd = [any(sp.expand(e.subs(y, yfree).subs(pt0).subs(s, sp.Rational(7, 3)) - e.subs(y, yfree).subs(pt0).subs(s, -sp.Rational(7, 3))) != 0
           for e in sg) for sg in sols]
print("  solutions not even in w3 (so not in C(x, y, z)):", sum(odd), "of 8")

print()
print("=== P^o -> P^o, k = 1: the two weight +-2 entries (lambda = u^2 resp. v^2) and two weight-0 ones ===")
tests = []
lam2p = planar(1, 2, +1)[0]
lam2m = planar(1, 2, -1)[0]
tests.append(("lambda_{+-} of weight +2", sp.Matrix([[0, lam2p], [0, 0]])))
tests.append(("lambda_{-+} of weight -2", sp.Matrix([[0, 0], [lam2m, 0]])))
w0 = planar(1, 0, +1)
tests.append(("lambda_{++} of weight 0 (a CKV)", sp.Matrix([[w0[3], 0], [0, 0]])))
tests.append(("lambda_{--} of weight 0 (a CKV)", sp.Matrix([[0, 0], [0, w0[7]]])))
for name, lam in tests:
    sig_planar = Ypl.inv() * lam * Ypl
    sig = sig_planar.applyfunc(lambda c: to_triangle(sp.together(c), 1))
    E = sig.applyfunc(bracket) + 2 * (CPo * sig - sig * CPo)
    res = [residual_mod_T(E[l, i]) for l in range(2) for i in range(2)]
    print("  %s: residual mod T:" % name, res)
    if 'weight +2' in name:
        print("     sigma (weight +2 solution) =", sig.applyfunc(nice).tolist())

print()
print("=== control: a wrong weight must fail (lambda_+ := a weight -1 solution in the weight +1 slot) ===")
lam = planar(1, 1, -1)[0]
sig_planar = Ypl.inv() * sp.Matrix([lam, 0])
try:
    sig = sp.Matrix([to_triangle(sp.together(c), 1) for c in sig_planar])
    print("  (the resulting sigma is not rotation invariant; the gauge z1 = 1 just evaluates it on a slice)")
    E = sp.Matrix([bracket(sig[l]) for l in range(2)]) + 2 * CPo * sig
    print("  residual:", [residual_mod_T(E[l]) != 0 for l in range(2)], "(True = equation violated, as it must be)")
except AssertionError:
    print("  rejected")
