# /// script
# dependencies = ["mpmath"]
# ///
"""Independent check of the psi_{3,0} formula (paper/fock_30_coefficient.tex, eq. 2).

Transcribed from the paper, not from src/.  Checks, at random interior points:
  k=1: (L-5) psi10 = -2V
  k=2: (L-12)psi21 = 0,  (L-12)psi20 = 8 psi21 - 2V psi10 + 2E
  k=3: (L-21)psi31 = -2V psi21,  (L-21)psi30 = 10 psi31 - 2V psi20 + 2E psi10
with L = Lambda^2 = -4 Laplacian(S^3), by central differences at high precision.
"""
import sys
from mpmath import mp, mpf, sin, cos, sqrt, log, atan, acos, asin, pi, catalan, clsin, quad, fabs

mp.dps = 50
H = mpf(10) ** -12          # FD step: truncation ~1e-24, roundoff ~1e-50/1e-24


def Cl2(x): return clsin(2, x)
def Lf(z): return mpf(0) if z == 0 else z * log(fabs(2 * sin(z))) + Cl2(2 * z) / 2
def Tf(z): return -z * log(fabs(2 * cos(z))) + Cl2(pi - 2 * z) / 2


def N(k, b, y):
    def f(t):
        P = 1 + b + (2 - 4 * y * y) * t * t + (1 - b) * t ** 4
        r = sqrt(P)
        return t ** k * log((1 + t) / (1 - t)) * (2 / pi) * atan(r / (-2 * y * t)) / r
    return quad(f, [0, mpf(1) / 2, 1])


def chi(al, th):
    mu = cos(th)
    x = al if al <= pi / 2 else pi - al
    s, c = sin(x), cos(x)
    v = s * mu
    sg, xi, g = sqrt(1 + s), sqrt(1 - v), sqrt(1 - v * v)
    be = asin(v)
    h = -(3 * pi + 10 - 16 * catalan) / (24 * pi)
    CL = (2 * be * log(s / (g + c)) + (be + x) * log(1 + mu) + (be - x) * log(1 - mu)
          - Cl2(x - be) - Cl2(pi + be - x) + Cl2(pi - x - be) + Cl2(x + be))
    return ((g + s - 2 * sg * xi) / 6
            + (-2 * pi * v * log(sg + xi) + pi * c * log((c + sg * xi) ** 2 / (sg ** 2 * (g + c)))
               + 2 * g * be + c * CL) / (6 * pi) + h * v)


def geom(al, th):
    v = sin(al) * cos(th)
    return v, sqrt(1 - v), sqrt(1 + sin(al))


def V(al, th, Z):
    v, xi, sg = geom(al, th)
    return 1 / xi - 2 * Z * sg / sin(al)


def psi10(al, th, Z, E, a21):
    v, xi, sg = geom(al, th)
    return xi / 2 - Z * sg


def psi21(al, th, Z, E, a21):
    return -Z * (pi - 2) * sin(al) * cos(th) / (3 * pi)


def psi20(al, th, Z, E, a21):
    v, xi, sg = geom(al, th)
    return ((1 - 2 * E) / 12 + Z * (chi(al, th) - sg * xi / 3) + Z * Z * (mpf(1) / 3 + sin(al) / 2)
            + (a21 - Z * (pi + 4) / (9 * pi)) * v)


def psi31(al, th, Z, E, a21):
    v, xi, sg = geom(al, th)
    return Z * (pi - 2) * xi * (5 * xi * xi - 6) / (36 * pi) + Z * Z * (pi - 2) * sg * v / (6 * pi)


def Dterm(al, th, Z):
    sa, ca = sin(al), cos(al)
    v, xi, sg = geom(al, th)
    be = acos(v)
    dl = cos(al / 2) - sin(al / 2)
    eta = sqrt(1 + v)
    x, p = al - pi / 2, be - pi
    dm = {-1: sg, 0: dl, 1: -sg, 2: -dl}

    def nu(m, z):
        if m in (0, 2):
            return -v - sa
        return 8 - v + 9 * sa - m * 8 * sg * z

    def K(m, z):
        sgn = (-1) ** m
        return (Z / (144 * pi) * (-dm[m] * (9 + 8 * v + 9 * sgn * sa) + 6 * sgn * xi * ca - z * (3 + 2 * v))
                + 5 * Z * Z * v * (dm[m] + z) / (32 * pi) + Z * Z * dl * nu(m, z) / (36 * pi))

    def e(z):
        return (Z * (7 * z * ca + sg * (9 * sa - 8 * v - 9)) / 72 - Z * xi * (1 + 5 * v) / 36
                + Z * Z * (137 * z * ca + sg * (64 * sa + 154 * v - 64)) / 288)

    tot = mpf(0)
    for eps in (1, -1):
        w, z = (x + eps * p) / 4, eps * eta
        tot += 4 * sum(K(m, z) * Lf(w + m * pi / 4) for m in (-1, 0, 1))
        tot += -4 * K(2, z) * Tf(w) + e(z) * log(fabs(2 * cos(w)))
    h = Z * eta * ((45 * Z - 4) * v - 6) / (36 * pi)
    tot += h * Lf((pi - be) / 2)
    tot += 2 * Z * Z / (9 * pi) * (-sin(al / 2) * (4 * ca + v) * Lf(al / 2)
                                   + cos(al / 2) * (4 * ca - v) * Lf((pi - al) / 2))
    qxx = Z * xi * (6 + (45 * Z - 4) * v) / (288 * pi)
    qx = Z * xi * ca * (28 + 9 * Z) / 576 - Z * Z * dl * v / (9 * pi)
    qpp = Z * Z * sg * (4 * sa - v - 4) / (36 * pi)
    qp = Z * eta * (5 * v - 1) / (36 * pi) + Z * Z * sg * sqrt(1 - v * v) / (18 * pi)
    tot += qxx * x * x + qx * x + qpp * p * p + qp * p
    l = log(2) + 4 * catalan / pi
    R = xi * ((1 + 2 * v) / 72
              + Z * ((1 + 5 * v) * l / 72 - pi * v / 36 - (15 + 91 * v) / (144 * pi) + (4 * sa + 3 + 27 * v) / 288)
              + Z * Z * (5 * pi * v / 64 + (71 + 375 * sa - 656 * v) / 864))
    R += sg * (Z * (sa - 6 + 8 * v) / 72 - Z ** 3 * (2 + 5 * sa) / 36
               + Z * Z * (-v / 12 * (l - 53 / (6 * pi)) + pi * (4 * sa + v - 4) / 144
                          - (503 * sa - 384 * v - 325) / 864))
    return tot + R


def psi30(al, th, Z, E, a21):
    sa, ca = sin(al), cos(al)
    v, xi, sg = geom(al, th)
    r2 = sqrt(mpf(2))
    out = Dterm(al, th, Z)
    out += Z * sg / 36 * (E * (4 + sa) - 18 * a21 * v) + xi / 72 * (6 * a21 - 5 * E + (30 * a21 - E) * v)
    for b in (ca, -ca):
        y = -xi / r2
        c0 = -r2 * Z * (9 * Z * b * b - 18 * Z - 8 * b * b + 8) / 576
        c2 = r2 * Z * (b - 1) * (90 * Z * y * y - 45 * Z - 18 * b - 32 * y * y + 16) / 288
        out += c0 * N(0, b, y) + c2 * N(2, b, y)
    b = -v
    for y in (-cos(al / 2), -sin(al / 2)):
        out += Z * Z * (1 - b * b) / 18 * N(0, b, y) + 2 * Z * Z * (b - 1) * (2 * y * y - 1) / 9 * N(2, b, y)
    return out


def Lam(f, al, th):
    """Lambda^2 f = -4 [f_aa + 2 cot(a) f_a + (f_tt + cot(t) f_t)/sin^2 a], O(h^4) stencils."""
    def d12(g):
        m2, m1, c, p1, p2 = g(-2 * H), g(-H), g(0), g(H), g(2 * H)
        return ((m2 - 8 * m1 + 8 * p1 - p2) / (12 * H),
                (-m2 + 16 * m1 - 30 * c + 16 * p1 - p2) / (12 * H * H))
    fa, faa = d12(lambda d: f(al + d, th))
    ft, ftt = d12(lambda d: f(al, th + d))
    return -4 * (faa + 2 * cos(al) / sin(al) * fa + (ftt + cos(th) / sin(th) * ft) / sin(al) ** 2)


if __name__ == "__main__":
    pts = [(mpf("0.8"), mpf("1.2")), (mpf("2.2"), mpf("2.4")), (mpf("0.31"), mpf("0.17")), (mpf("1.9"), mpf("0.6"))]
    Z, E, a21 = mpf("1.7"), mpf("-2.2"), mpf("0.31")      # generic: all 8 sectors active
    par = (Z, E, a21)
    for al, th in pts:
        at = lambda f: (lambda a, t: f(a, t, *par))
        Vv = V(al, th, Z)
        res = {
            "10": Lam(at(psi10), al, th) - 5 * psi10(al, th, *par) + 2 * Vv,
            "21": Lam(at(psi21), al, th) - 12 * psi21(al, th, *par),
            "20": Lam(at(psi20), al, th) - 12 * psi20(al, th, *par)
                  - (8 * psi21(al, th, *par) - 2 * Vv * psi10(al, th, *par) + 2 * E),
            "31": Lam(at(psi31), al, th) - 21 * psi31(al, th, *par) + 2 * Vv * psi21(al, th, *par),
        }
        if "--fast" not in sys.argv:
            res["30"] = (Lam(at(psi30), al, th) - 21 * psi30(al, th, *par)
                         - (10 * psi31(al, th, *par) - 2 * Vv * psi20(al, th, *par) + 2 * E * psi10(al, th, *par)))
        print(f"(alpha,theta)=({al},{th})  psi30={mp.nstr(psi30(al, th, *par), 25)}")
        print("   residuals: " + "  ".join(f"{k}:{mp.nstr(r, 3)}" for k, r in res.items()))
