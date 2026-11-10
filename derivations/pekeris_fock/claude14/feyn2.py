# (L4+)^r of the two-centre source of psi41^(2) as a ONE-dimensional integral with closed-form integrand (r = 1: psi41^(2)pure,
# r = 2: A5 = L4+[psi41^(2)pure]).
#
# Zonal calculus.  For p in the unit ball, a = p.x, b = |p|^2, rho = sqrt(b), cos(gamma) = a/rho,
#   kappa = (1 - sqrt(1-b))/rho,   z = kappa e^{i gamma},  zb = conj(z):   a = (z+zb)/(1+z zb),  b = 4 z zb/(1+z zb)^2.
# A zonal function  sum_m phi_m(kappa^2) Im(z^m)/Im(z)  has its m-th term in the degree-(m-1) harmonics, on which
#   Lambda^2 - 32 = 4 (m^2 - 9);   the k = 4 harmonics are m = 3.     =>  L4+ : phi_m -> phi_m/(4(m^2-9)), m != 3 (m = 3 dropped).
# With  Phi(z; kappa^2) = sum_m phi_m z^m  the function is  [Phi(z) - Phi(zb)]/(z - zb), and
#   1/l       : Phi0 = (1+k2) z/(1-z)                                   (l = 1 - p.x)
#   log l     : Phi1 = z log(1-z) - k2 log(1-z)/z - z log(1+k2)
#   l log l   : Phi2 = Phi1 - (z Phi1 + k2 Phi1/z)/(1+k2)               (multiplication by z+zb: Phi -> z Phi + k2 Phi/z)
# (constants dropped; z^-n == -k2^-n z^n).  Dividing the Taylor coefficients by (4(m^2-9))^r gives Li_1..Li_r(z) in closed form.
import sympy as sp, mpmath as mp, sys

z, zb, k2, jj = sp.symbols('z zb k2 j')


def Li(n, x):
    return -sp.log(1 - x) if n == 1 else sp.polylog(n, x)


def series_sum(R, k, j0, x):
    """sum_{j >= j0, j+k != 3} R(j) x^(j+k), R rational with poles at integers (pole inside the range only at j = 3-k)."""
    out = 0
    for term in sp.Add.make_args(sp.apart(R, jj)):
        num, den = sp.fraction(sp.together(term))
        pol = sp.Poly(den, jj)
        roots = sp.roots(pol)
        assert len(roots) == 1, term
        a, n = list(roots.items())[0]
        A = sp.simplify(term * (jj - a)**n)
        assert A.free_symbols <= set(), (term, A)
        a = int(a)
        lo = j0 - a
        if lo >= 1:
            s = Li(n, x) - sum(x**i / sp.Integer(i)**n for i in range(1, lo))
            if 3 - k >= j0:          # the dropped m = 3 term of this (regular) partial fraction
                s -= x**(3 - k - a) / sp.Integer(3 - k - a)**n
        else:
            assert a == 3 - k, (a, k)
            s = Li(n, x) + sum(x**i / sp.Integer(i)**n for i in range(lo, 0))
        out += A * x**(k + a) * s
    return out


def Jr(terms, r, x):
    """terms: list of (coef(k2), k, kind); returns closed form of sum_{m>=1, m!=3} phi_m x^m/(4(m^2-9))^r."""
    out = 0
    lam = lambda m: (4 * (m**2 - 9))**r
    for coef, k, kind in terms:
        if kind == 'mono':
            ms = [(k, sp.Integer(1))]
            rest = None
        elif kind == 'log':          # -sum_{j>=1} x^(j+k)/j
            ms = [(j + k, -sp.Rational(1, j)) for j in range(1, 1 - k)]
            rest = (-1 / jj, max(1, 1 - k))
        else:                        # geo: sum_{j>=0} x^(j+k)
            ms = [(j + k, sp.Integer(1)) for j in range(0, 1 - k)]
            rest = (sp.Integer(1), max(0, 1 - k))
        for m, cf in ms:
            if m == 0:
                continue
            if m < 0:
                m, cf = -m, -cf * k2**m
            if m != 3:
                out += coef * cf * x**m / lam(m)
        if rest:
            R0, j0 = rest
            if r == 0:
                out += coef * (x**k * sp.log(1 - x) if kind == 'log' else x**k / (1 - x))
                out -= coef * sum(cf * x**m for m, cf in [(j + k, (-sp.Rational(1, j) if kind == 'log' else 1)) for j in range((1 if kind == 'log' else 0), j0)])
            else:
                out += coef * series_sum(R0 / lam(jj + k), k, j0, x)
    return out


def shift_terms(terms):
    """Phi -> Phi - (z Phi + k2 Phi/z)/(1+k2)"""
    out = list(terms)
    for coef, k, kind in terms:
        out.append((-coef / (1 + k2), k + 1, kind))
        out.append((-coef * k2 / (1 + k2), k - 1, kind))
    return out


PHI0 = [(1 + k2, 1, 'geo')]
PHI1 = [(sp.Integer(1), 1, 'log'), (-k2, -1, 'log'), (-sp.log(1 + k2), 1, 'mono')]
PHI2 = shift_terms(PHI1)


def zonal(terms, r):
    F = Jr(terms, r, z)
    Fb = F.subs(z, zb)
    return ((F - Fb) / (z - zb)).subs(k2, z * zb)


def build(r):
    """integrand pieces as mpmath functions of (p1, p2, u, w)."""
    p1, p2, u, w = sp.symbols('p1 p2 u w', real=True)
    a = p1 * u + p2 * w; b = p1**2 + p2**2
    rho = sp.sqrt(b); kap = (1 - sp.sqrt(1 - b)) / rho; c = a / rho
    zz = kap * (c + sp.I * sp.sqrt(1 - c**2)); zzb = kap * (c - sp.I * sp.sqrt(1 - c**2))
    Z, Zb = sp.symbols('Z Zb')
    H = [zonal(T, r).subs({z: Z, zb: Zb}) for T in (PHI0, PHI1, PHI2)]

    # chain rule by hand (keeps the expressions small)
    def d(expr, v):          # total derivative wrt p_v of an expression in (Z, Zb, p1, p2)
        return sp.diff(expr, Z) * sp.Symbol('dZ%d' % v) + sp.diff(expr, Zb) * sp.Symbol('dZb%d' % v) + sp.diff(expr, [p1, p2][v - 1])
    dZ = {1: sp.diff(zz, p1), 2: sp.diff(zz, p2)}; dZb = {1: sp.diff(zzb, p1), 2: sp.diff(zzb, p2)}
    d22Z = sp.diff(zz, p2, 2); d22Zb = sp.diff(zzb, p2, 2); d12Z = sp.diff(zz, p1, p2); d12Zb = sp.diff(zzb, p1, p2)
    Hz = lambda h: (sp.diff(h, Z), sp.diff(h, Zb), sp.diff(h, Z, 2), sp.diff(h, Z, Zb), sp.diff(h, Zb, 2))
    h1 = Hz(H[1]); h2 = Hz(H[2])
    s = sp.symbols('z2 zb2 z1 zb1 z22 zb22 z12 zb12')
    z2s, zb2s, z1s, zb1s, z22s, zb22s, z12s, zb12s = s
    d2H1 = h1[0] * z2s + h1[1] * zb2s
    d22H2 = h2[2] * z2s**2 + 2 * h2[3] * z2s * zb2s + h2[4] * zb2s**2 + h2[0] * z22s + h2[1] * zb22s
    d12H2 = h2[2] * z1s * z2s + h2[3] * (z1s * zb2s + zb1s * z2s) + h2[4] * zb1s * zb2s + h2[0] * z12s + h2[1] * zb12s
    geo = sp.lambdify((p1, p2, u, w), [zz, zzb, dZ[2], dZb[2], dZ[1], dZb[1], d22Z, d22Zb, d12Z, d12Zb], 'mpmath', cse=True)
    val = sp.lambdify((Z, Zb) + s, [H[0], d2H1, d22H2, d12H2], 'mpmath', cse=True)
    return geo, val


def integrand_fn(r):
    geo, val = build(r)

    def f(x, u, w):
        # t = sin^2 x; returns the integrand times sqrt(t(1-t)); evaluated at 4x working precision (1 - |p|^2 = 2t(1-t) cancels)
        dps = mp.mp.dps
        if min(x, mp.pi / 2 - x) < mp.mpf(10)**(-dps):
            return mp.mpf(0)
        with mp.workdps(4 * dps):
            t = mp.sin(x)**2
            tot = mp.mpf(0)
            for sg in (1, -1):
                g = geo(sg * t, mp.cos(x)**2, u, w)
                h0, d2h1, d22h2, d12h2 = val(*g)
                tot += -h0 / 3 + mp.mpf(7) / 3 * d2h1 + mp.mpf(5) / 3 * d22h2 + sg * d12h2
            tot = mp.re(tot)
        return +tot
    return f


def value(f, alpha, theta):
    u = mp.cos(alpha); w = mp.sin(alpha) * mp.cos(theta)
    B = (mp.pi - 2) / (3 * mp.pi)
    # t = sin^2(x): dt/sqrt(t(1-t)) = 2 dx  (removes the endpoint square roots; log endpoint singularities remain -> tanh-sinh)
    g = lambda x: 2 * f(x, u, w)
    return B / (mp.sqrt(2) * mp.pi) * mp.quad(g, [0, mp.pi / 8, mp.pi / 4, 3 * mp.pi / 8, mp.pi / 2])


if __name__ == '__main__':
    mp.mp.dps = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    npts = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    # series check of the closed forms
    zt, kt = mp.mpc('0.3', '0.4'), mp.mpf('0.37')
    for name, T in (('Phi0', PHI0), ('Phi1', PHI1), ('Phi2', PHI2)):
        for r in (0, 1, 2):
            cf = sp.lambdify((z, k2), Jr(T, r, z), 'mpmath')(zt, kt)
            ser = sp.lambdify((z, k2), sp.series(Jr(T, 0, z), z, 0, 60).removeO(), 'mpmath')
            poly = sp.Poly(sp.series(Jr(T, 0, z), z, 0, 70).removeO(), z)
            tot = 0
            for (m,), cc in poly.terms():
                if m >= 1 and (r == 0 or m != 3):
                    tot += sp.lambdify(k2, cc, 'mpmath')(kt) * zt**m / (4 * (m * m - 9))**r if r else sp.lambdify(k2, cc, 'mpmath')(kt) * zt**m
            print(name, r, "closed - series", mp.nstr(abs(cf - tot), 5))
    rows = [l.split() for l in open('ref41.txt')][:npts]
    for r in (1, 2):
        f = integrand_fn(r)
        for row in rows:
            al, th = mp.mpf(row[0]), mp.mpf(row[1])
            v = value(f, al, th)
            ref = mp.mpf(row[2 if r == 1 else 3])
            print("r =", r, "alpha, theta =", mp.nstr(al, 6), mp.nstr(th, 6), " integral", mp.nstr(v, 20), " ref", mp.nstr(ref, 20), " diff", mp.nstr(v - ref, 5), flush=True)
