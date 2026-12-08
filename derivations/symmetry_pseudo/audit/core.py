"""Audit core (written from scratch; imports nothing from the parent folder).

Phase space R^6 x R^6, {A,B} = d_pA.d_qB - d_qA.d_pB, D = {T,.} = p.d_q.
A "Coulomb term" j is given by a pair of 3-vectors (x_j(q), k_j(p)) with D x_j = k_j:
    R_j = |x_j|,  B_j = x_j.k_j,  alpha_j = k_j.k_j,   V_j = c_j / R_j,
    W_j = (c_j / (2 sqrt(alpha_j))) log[(B_j + sqrt(alpha_j) R_j)/(B_j - sqrt(alpha_j) R_j)],   D W_j = V_j.
Radicals R_j, sqrt(alpha_j) and the log are kept as symbols with a hand-written chain rule, so that the
branches can be followed along complex contours.
"""
import sympy as sp
import mpmath as mp

q1 = sp.Matrix(sp.symbols("q1x q1y q1z"))
q2 = sp.Matrix(sp.symbols("q2x q2y q2z"))
p1 = sp.Matrix(sp.symbols("p1x p1y p1z"))
p2 = sp.Matrix(sp.symbols("p2x p2y p2z"))
QS = list(q1) + list(q2)
PS = list(p1) + list(p2)
XS = QS + PS
Lvec = q1.cross(p1) + q2.cross(p2)


class Term:
    def __init__(self, name, x, k, c):
        self.name, self.x, self.k, self.c = name, x, k, c
        self.R, self.S, self.LG = sp.symbols(f"R_{name} S_{name} LG_{name}")
        self.Q = x.dot(x)
        self.B = x.dot(k)
        self.al = k.dot(k)
        self.V = c / self.R
        self.W = c / (2 * self.S) * self.LG
        # partial derivatives of the dependent symbols
        self.d = {}
        for v in XS:
            dR = sp.diff(self.Q, v) / (2 * self.R)
            dS = sp.diff(self.al, v) / (2 * self.S)
            dB = sp.diff(self.B, v)
            up = dB + dS * self.R + self.S * dR
            dn = dB - dS * self.R - self.S * dR
            dLG = up / (self.B + self.S * self.R) - dn / (self.B - self.S * self.R)
            self.d[v] = {self.R: dR, self.S: dS, self.LG: dLG}


def nuc1(c=-1): return Term("1", q1, p1, c)
def nuc2(c=-1): return Term("2", q2, p2, c)
def ee(c=1): return Term("12", q1 - q2, p1 - p2, c)
def cm(c=-1): return Term("cm", q1 + q2, p1 + p2, c)


def td(expr, v, terms):
    """total derivative with respect to the phase-space variable v"""
    out = sp.diff(expr, v)
    for T in terms:
        for s, ds in T.d[v].items():
            de = sp.diff(expr, s)
            if de != 0:
                out += de * ds
    return out


def br(A, B, terms):
    return sum(td(A, PS[i], terms) * td(B, QS[i], terms) - td(A, QS[i], terms) * td(B, PS[i], terms) for i in range(6))


def Dflow(A, terms):
    return sum(PS[i] * td(A, QS[i], terms) for i in range(6))


def symargs(terms):
    a = list(XS)
    for T in terms:
        a += [T.R, T.S]
    return a


def lamb(exprs, terms, extra=()):
    return sp.lambdify(symargs(terms) + list(extra), exprs, "mpmath", cse=True)


def first_order(f, T, terms):
    """s1_T = {f, W_T}; returns (expression without log, coefficient of the log)"""
    s = br(f, T.W, terms)
    return s.subs(T.LG, 0), sp.diff(s, T.LG)


def mixed_source(sA, sB, A, B, terms):
    """{s1_A, V_B} + {s1_B, V_A}  (V depends on q only)"""
    return sum(td(sA, PS[i], terms) * td(B.V, QS[i], terms) + td(sB, PS[i], terms) * td(A.V, QS[i], terms) for i in range(6))


# ---------- numerics: contour around the two roots of Q_A, confocal ellipse ----------
def vdot(x, y): return sum(a * b for a, b in zip(x, y))


def numvec(M, q, p):
    """evaluate a sympy 3-vector linear in q or p"""
    f = sp.lambdify(XS, list(M), "mpmath")
    return f(*q, *p)


def roots(T, q, p):
    x = numvec(T.x, q, p); k = numvec(T.k, q, p)
    al, B, Q = vdot(k, k), vdot(x, k), vdot(x, x)
    d = mp.sqrt(B * B - al * Q)
    return al, (-B + d) / al, (-B - d) / al


def contour(A, B, q, p, n, mufrac=mp.mpf(1) / 2):
    alA, tp, tm = roots(A, q, p)
    alB, s1, s2 = roots(B, q, p)
    c, e = (tp + tm) / 2, (tp - tm) / 2
    mus = [abs(mp.re(mp.acosh((s - c) / e))) for s in (s1, s2)]
    mu = mufrac * min(mus)
    SA, SB = mp.sqrt(alA), mp.sqrt(alB)
    nodes = []
    prev = None
    for j in range(n):
        z = mp.mpc(mu, 2 * mp.pi * j / n)
        t = c + e * mp.cosh(z)
        RA = SA * e * mp.sinh(z)          # exact square root of Q_A on the ellipse, single valued
        RB = SB * mp.sqrt((t - s1) * (t - s2))
        if prev is not None and mp.re(RB * mp.conj(prev)) < 0:
            RB = -RB
        prev = RB
        nodes.append((t, e * mp.sinh(z) * 1j * 2 * mp.pi / n, RA, RB))
    # closure of the branch of R_B
    z = mp.mpc(mu, 0); t0 = c + e * mp.cosh(z)
    assert mp.re(nodes[-1][3] * mp.conj(nodes[0][3])) > 0, "R_B not single valued on the contour"
    return nodes, (SA, SB), mu


def ellipse_mu(A, B, q, p, mufrac=mp.mpf(1) / 2):
    alA, tp, tm = roots(A, q, p)
    alB, s1, s2 = roots(B, q, p)
    c, e = (tp + tm) / 2, (tp - tm) / 2
    return mufrac * min(abs(mp.re(mp.acosh((s - c) / e))) for s in (s1, s2))


def period(func, A, B, q, p, n=None, mufrac=mp.mpf(1) / 2, extra=()):
    """oint_c func dt, func = lamb(list of expressions, [A, B]); returns list.
    Trapezoid rule on the ellipse: the integrand is analytic in the strip |Im z - ...| < mu on both sides
    (foci inside, nearest root of Q_B at 2 mu for mufrac = 1/2), error ~ exp(-n mu); n mu >= 80 by default."""
    if n is None:
        n = int(max(400, mp.ceil(80 / ellipse_mu(A, B, q, p, mufrac))))
    nodes, (SA, SB), mu = contour(A, B, q, p, n, mufrac)
    tot = None
    for t, w, RA, RB in nodes:
        qt = [q[i] + t * p[i] for i in range(6)]
        val = func(*qt, *p, RA, SA, RB, SB, *extra)
        val = [v * w for v in val]
        tot = val if tot is None else [a + b for a, b in zip(tot, val)]
    return tot, mu


def leaf(q0, p, al, be, ga):
    return [q0[i] + al * p[i] + ga * p[3 + i] for i in range(3)] + [q0[3 + i] + ga * p[i] + be * p[3 + i] for i in range(3)]


def svals(rows):
    M = mp.matrix(rows)
    S = mp.svd_c(M, compute_uv=False)
    return [abs(S[i]) for i in range(len(S))]
