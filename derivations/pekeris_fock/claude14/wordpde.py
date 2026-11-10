# Word-space form of (Lambda^2 - 32) psi = h in the separating coordinates
#   phi = (alpha - beta)/4 + pi/8,  eta = (alpha + beta)/4 - 3pi/8,  beta = acos(v)      (phi in [0, pi/4], eta in [-pi/4, 0])
#   alpha = 2phi + 2eta + pi/2,  beta = 2eta - 2phi + pi,  exchange alpha -> pi - alpha  <=>  (phi, eta) -> (-eta, -phi)
#   Lambda^2 = -[d_phi s4(phi) d_phi - d_eta s4(eta) d_eta]/(s4(phi) - s4(eta)),  s4(x) = sin(4x)
#   => E psi := [d s4 d]_phi psi - [d s4 d]_eta psi + 32 (s4phi - s4eta) psi = -(s4phi - s4eta) h
# Functions: psi = sum_{(w1,w2)} P_{w1,w2}(zeta, omega) I_{w1}(phi) I_{w2}(eta), zeta = exp(2i phi), omega = exp(2i eta),
# P real Laurent polynomials, I_w iterated integrals from 0:  I_{w a}(x) = int_0^x I_w(t) a(t) dt  with letters
#   '0': 1,  's': cot(x),  'c': cot(x+pi/2) = -tan x,  'p': cot(x+pi/4),  'm': cot(x+3pi/4)
# (I_s = log sin x regularised, I_c = log cos x, I_p = log(sqrt2 sin(x+pi/4)), I_m = log(sqrt2 cos(x+pi/4))).
# Words not starting with 's' are analytic at x = 0  ("regular words").
import itertools, numpy as np
from collections import defaultdict

LET = '0scpm'
EPS = {'s': 1, 'c': -1, 'p': 1j, 'm': -1j}


def padd(P, Q, c=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) + c * v
    return {k: v for k, v in R.items() if v != 0}


def pmul(P, Q):
    R = defaultdict(complex)
    for (a, b), u in P.items():
        for (c, d), v in Q.items():
            R[(a + c, b + d)] += u * v
    return {k: v for k, v in R.items() if v != 0}


def pscale(P, c):
    return {k: c * v for k, v in P.items()} if c != 0 else {}


def dphi(P):
    return {k: 2j * k[0] * v for k, v in P.items() if k[0] != 0}


def deta(P):
    return {k: 2j * k[1] * v for k, v in P.items() if k[1] != 0}


def swap(P):  # function of phi -> same function of eta
    return {(b, a): v for (a, b), v in P.items()}


S4P = {(2, 0): 1 / 2j, (-2, 0): -1 / 2j}
S4E = swap(S4P)
S4D = padd(S4P, S4E, -1)
MFAC = pmul(S4P, S4E)


def qlet(a):  # s4(phi) * letter_a(phi), a polynomial
    if a == '0':
        return dict(S4P)
    e = EPS[a]
    A = {(1, 0): e, (0, 0): 1}
    B = {(3, 0): e**3, (2, 0): e**2, (1, 0): e, (0, 0): 1}
    return {(k[0] - 2, 0): v / 2 for k, v in pmul(A, B).items()}


QP = {a: qlet(a) for a in LET}
QE = {a: swap(QP[a]) for a in LET}
DQP = {a: dphi(QP[a]) for a in LET}
DQE = {a: deta(QE[a]) for a in LET}


def Eop(P):
    t1 = dphi(pmul(S4P, dphi(P)))
    t2 = deta(pmul(S4E, deta(P)))
    return padd(padd(t1, t2, -1), pmul(S4D, P), 32)


def cosp(a, b):
    return {(a, b): 0.5, (-a, -b): 0.5}


def sinp(a, b):
    return {(a, b): 1 / 2j, (-a, -b): -1 / 2j}


# geometry as polynomials
S_ = cosp(1, 1)                      # sin(alpha) = cos(2phi + 2eta)
C_ = pscale(sinp(1, 1), -1)          # cos(alpha) = -sin(2phi + 2eta)
V_ = pscale(cosp(-1, 1), -1)         # v = -cos(2eta - 2phi)
Q_ = padd(cosp(1, 0), cosp(0, 1))    # Q = xi sigma = cos 2phi + cos 2eta
ONE = {(0, 0): 1.0}
Y40 = padd(pscale(pmul(C_, C_), 4), ONE, -1)
Y42 = padd(pscale(pmul(V_, V_), 1.5), pmul(S_, S_), -0.5)
CV = pmul(C_, V_)
H3 = [Y40, Y42, CV]


def words(maxlen, regular=True):
    out = ['']
    for n in range(1, maxlen + 1):
        for t in itertools.product(LET, repeat=n):
            w = ''.join(t)
            if regular and w[0] == 's':
                continue
            out.append(w)
    return out


def monobasis(d):
    B = [dict(ONE)]
    for a in range(0, d + 1):
        for b in range(-d, d + 1):
            if a == 0 and b <= 0:
                continue
            B.append(cosp(a, b))
            B.append(sinp(a, b))
    return B


class System:
    """Unknowns: real coefficients of P_u (u = word pair); rows: real/imag parts of the polynomial identities."""

    def __init__(self, wmax, deg, regular=True, top_h3=True, pairfilter=None, degfun=None):
        W = words(wmax, regular)
        self.pairs = [(a, b) for a in W for b in W if len(a) + len(b) <= wmax]
        if pairfilter:
            self.pairs = [u for u in self.pairs if pairfilter(u)]
        self.pairset = set(self.pairs)
        self.cols = []        # (pair, basis poly)
        mb = {}
        for u in self.pairs:
            if top_h3 and len(u[0]) + len(u[1]) == wmax:
                basis = H3
            else:
                dd = degfun(u) if degfun else deg
                if dd not in mb:
                    mb[dd] = monobasis(dd)
                basis = mb[dd]
            for B in basis:
                self.cols.append((u, B))
        self.ncol = len(self.cols)
        self.extra = []       # extra columns: (pair, poly) entering the equations directly (e.g. -p0 Y40 source)
        self.rowidx = {}
        self.entries = defaultdict(float)   # (row, col) -> value
        for j, (u, B) in enumerate(self.cols):
            for uu, R in self.apply(u, B).items():
                self.put(uu, R, j)

    def apply(self, u, P):
        """E(P I_u1 I_u2), times MFAC, as {pair: poly}."""
        u1, u2 = u
        out = {u: pmul(MFAC, Eop(P))}

        def acc(k, R):
            out[k] = padd(out.get(k, {}), R)

        if u1:
            a = u1[-1]
            acc((u1[:-1], u2), pmul(MFAC, padd(pscale(pmul(QP[a], dphi(P)), 2), pmul(DQP[a], P))))
            if len(u1) >= 2:
                acc((u1[:-2], u2), pmul(S4E, pmul(pmul(QP[a], QP[u1[-2]]), P)))
        if u2:
            b = u2[-1]
            acc((u1, u2[:-1]), pscale(pmul(MFAC, padd(pscale(pmul(QE[b], deta(P)), 2), pmul(DQE[b], P))), -1))
            if len(u2) >= 2:
                acc((u1, u2[:-2]), pscale(pmul(S4P, pmul(pmul(QE[b], QE[u2[-2]]), P)), -1))
        return out

    def rows_of(self, uu, R):
        for (a, b), v in R.items():
            if a < 0 or (a == 0 and b < 0):
                continue
            for part, x in ((0, v.real), (1, v.imag)):
                if x != 0:
                    key = (uu, a, b, part)
                    if key not in self.rowidx:
                        self.rowidx[key] = len(self.rowidx)
                    yield self.rowidx[key], x

    def put(self, uu, R, j):
        assert uu in self.pairset, uu
        for r, x in self.rows_of(uu, R):
            self.entries[(r, j)] += x

    def add_source_column(self, srcpolys):
        """srcpolys: {pair: poly} = h_u (already multiplied by (s4phi - s4eta) if premult) -> column of -MFAC*S4D*h."""
        j = self.ncol + len(self.extra)
        self.extra.append(srcpolys)
        for uu, R in srcpolys.items():
            self.put(uu, R, j)
        return j

    def rhs_poly(self, h, premult=False):
        """h: {pair: poly}; returns {pair: poly} = -MFAC (s4phi - s4eta) h_u   (premult: h already contains (s4phi - s4eta))."""
        return {u: pscale(pmul(MFAC, P if premult else pmul(S4D, P)), -1) for u, P in h.items()}

    def matrix(self):
        import scipy.sparse as sp
        n = self.ncol + len(self.extra)
        keys = list(self.entries.keys())
        r = [k[0] for k in keys]; c = [k[1] for k in keys]; v = [self.entries[k] for k in keys]
        return sp.csr_matrix((v, (r, c)), shape=(len(self.rowidx), n))


def real_poly_eval(P, phi, eta):
    import cmath
    return sum((v * cmath.exp(2j * (a * phi + b * eta))) for (a, b), v in P.items()).real
