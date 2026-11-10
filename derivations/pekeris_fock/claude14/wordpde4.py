# Four one-variable families of iterated integrals:  I_w1(phi) I_w2(eta) I_w3(psi) I_w4(chi),
#   psi = phi + eta = alpha/2 - pi/4,   chi = phi - eta = (pi - beta)/2,
# letters (all cot(x + theta)):  phi, eta: '0scpm' as in wordpde.py;
#   psi: 's' d = r1 - r2, 'c' sigma = r1 + r2, 'p' r2, 'm' r1;      chi: 's' h = sqrt(1+v), 'c' xi.
# Coefficients: Laurent polynomials in (zeta, omega) over s^J c^Jc g^K  (s = sin alpha, c = cos alpha, g = sin beta).
# Equations E psi = -(s4phi - s4eta) h are multiplied by S4P S4E s^(J+2) c^(Jc+2) g^(K+2).
from wordpde import *
import numpy as np, scipy.sparse as sp, itertools
from fractions import Fraction
from math import lcm

G_ = sinp(1, -1)
DENS = [S4P, S4E, S_, C_, G_]
DDEN = [[dphi(d) for d in DENS], [deta(d) for d in DENS]]
DER = (dphi, deta)
ND = len(DENS)
Z0 = (0,) * ND


def ppow(P, n):
    R = dict(ONE)
    for _ in range(n):
        R = pmul(R, P)
    return R


def e_(k, n=1):
    return tuple(n if i == k else 0 for i in range(ND))


# letters: (numerator, exponent vector)
LETTERS = [
    {'0': (ONE, Z0), **{a: (QP[a], e_(0)) for a in 'scpm'}},
    {'0': (ONE, Z0), **{a: (QE[a], e_(1)) for a in 'scpm'}},
    {'0': (ONE, Z0), 's': (pscale(padd(ONE, S_), -1), e_(3)), 'c': (padd(ONE, S_, -1), e_(3)),
     'p': (padd(ONE, C_), e_(2)), 'm': (pscale(padd(ONE, C_, -1), -1), e_(2))},
    {'0': (ONE, Z0), 's': (padd(ONE, V_, -1), e_(4)), 'c': (pscale(padd(ONE, V_), -1), e_(4))},
]
# d(family variable)/d(phi), d/d(eta)
SGN = [(1, 0), (0, 1), (1, 1), (1, -1)]


def rderiv(R, i):
    num, ex = R
    idx = [k for k in range(ND) if ex[k] > 0 and DDEN[i][k]]
    t = DER[i](num)
    for k in idx:
        t = pmul(t, DENS[k])
    for k in idx:
        u = pscale(pmul(num, DDEN[i][k]), -ex[k])
        for l in idx:
            if l != k:
                u = pmul(u, DENS[l])
        t = padd(t, u)
    return (t, tuple(e + (1 if k in idx else 0) for k, e in enumerate(ex)))


def rmul(R, L):
    return (pmul(R[0], L[0]), tuple(a + b for a, b in zip(R[1], L[1])))


def rmul_den(R, k):  # multiply by DENS[k]
    num, ex = R
    if ex[k] > 0:
        return (num, tuple(e - (1 if i == k else 0) for i, e in enumerate(ex)))
    return (pmul(num, DENS[k]), ex)


def rto(R, EX):
    num, ex = R
    for k in range(ND):
        assert ex[k] <= EX[k], (ex, EX)
        for _ in range(EX[k] - ex[k]):
            num = pmul(num, DENS[k])
    return num


def D(F, i):
    """derivative of {tuple: [Rat, ...]}"""
    out = {}
    for tup, lst in F.items():
        for R in lst:
            out.setdefault(tup, []).append(rderiv(R, i))
            for f in range(4):
                sg = SGN[f][i]
                if sg and tup[f]:
                    t2 = tup[:f] + (tup[f][:-1],) + tup[f + 1:]
                    L = LETTERS[f][tup[f][-1]]
                    out.setdefault(t2, []).append(rmul((pscale(R[0], sg), R[1]), L))
    return out


def Efun(F, EX):
    """E F as {tuple: poly} over the common denominator DENS^EX."""
    a = {t: [rmul_den(R, 0) for R in l] for t, l in D(F, 0).items()}
    a = D(a, 0)
    b = {t: [rmul_den(R, 1) for R in l] for t, l in D(F, 1).items()}
    b = D(b, 1)
    out = {}
    for t, l in a.items():
        for R in l:
            out[t] = padd(out.get(t, {}), rto(R, EX))
    for t, l in b.items():
        for R in l:
            out[t] = padd(out.get(t, {}), rto(R, EX), -1)
    for t, l in F.items():
        for R in l:
            out[t] = padd(out.get(t, {}), rto((pmul(R[0], S4D), R[1]), EX), 32)
    return {t: P for t, P in out.items() if P}


def fam_words(letters, maxlen, regular=True):
    out = ['']
    for n in range(1, maxlen + 1):
        for t in itertools.product(letters, repeat=n):
            w = ''.join(t)
            if regular and w[0] == 's':
                continue
            out.append(w)
    return out


def exact_kernel(cols):
    """cols: list of {key: complex(dyadic)}; returns integer-ish null vectors (lists of floats)."""
    rows = {}
    for R in cols:
        for k in R:
            rows.setdefault(k, len(rows))
    n = len(cols)
    M = {}
    for j, R in enumerate(cols):
        for k, v in R.items():
            if v.real:
                M.setdefault(2 * rows[k], {})[j] = Fraction(v.real)
            if v.imag:
                M.setdefault(2 * rows[k] + 1, {})[j] = Fraction(v.imag)
    M = list(M.values())
    piv = {}
    for row in M:
        row = dict(row)
        while row:
            c = min(row)
            if c in piv:
                f = row[c]
                for k, v in piv[c].items():
                    nv = row.get(k, 0) - f * v
                    if nv:
                        row[k] = nv
                    else:
                        row.pop(k, None)
            else:
                pv = row[c]
                piv[c] = {k: v / pv for k, v in row.items()}
                break
    # back-substitute
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        vec = {f: Fraction(1)}
        for c in sorted(piv, reverse=True):
            s = sum(v * vec.get(k, 0) for k, v in piv[c].items() if k != c)
            if s:
                vec[c] = -s
        den = 1
        for x in vec.values():
            den = lcm(den, x.denominator)
        out.append({k: float(v * den) for k, v in vec.items()})
    return out


class System4:
    def __init__(self, wmax, deg, J=0, Jc=0, K=0, letters=('0scpm', '0scpm', '0scpm', '0sc'), tuplefilter=None, halfshift=False):
        self.J, self.Jc, self.K = J, Jc, K
        self.EX = (1, 1, J + 2, Jc + 2, K + 2)
        self.ex0 = (0, 0, J, Jc, K)
        self.wmax = wmax
        W = [fam_words(l, wmax) if l else [''] for l in letters]
        self.tuples = [t for t in itertools.product(*W) if sum(map(len, t)) <= wmax]
        if tuplefilter:
            self.tuples = [t for t in self.tuples if tuplefilter(t)]
        self.tset = set(self.tuples)
        self.mono = monobasis(deg + J + Jc + K)
        if halfshift:   # odd-odd sector: exponents in Z + 1/2
            self.mono = [m for a in range(0, deg + J + Jc + K + 1) for b in range(-deg - J - Jc - K - 1, deg + J + Jc + K + 1)
                         for m in (cosp(a + 0.5, b + 0.5), sinp(a + 0.5, b + 0.5))]
        empty = ('', '', '', '')
        kc = [Efun({empty: [(B, self.ex0)]}, self.EX).get(empty, {}) for B in self.mono]
        self.top = []
        for vec in exact_kernel(kc):
            P = {}
            for j, c in vec.items():
                P = padd(P, self.mono[j], c)
            self.top.append(P)
        self.cols = []
        for t in self.tuples:
            basis = self.top if sum(map(len, t)) == wmax else self.mono
            for B in basis:
                self.cols.append((t, B))
        self.ncol = len(self.cols)
        self.next = 0
        self.rowidx = {}
        self.ent = {}
        cache = {}
        for j, (t, B) in enumerate(self.cols):
            tails = tuple(w[-2:] for w in t)
            key = (tails, id(B))
            if key not in cache:
                cache[key] = Efun({tails: [(B, self.ex0)]}, self.EX)
            for tt, R in cache[key].items():
                full = tuple(w[:len(w) - len(tl)] + x for w, tl, x in zip(t, tails, tt))
                self.put(full, R, j)

    def put(self, tup, R, j):
        assert tup in self.tset, tup
        for (a, b), v in R.items():
            if a < 0 or (a == 0 and b < 0):
                continue
            for part, x in ((0, v.real), (1, v.imag)):
                if abs(x) > 1e-13:
                    key = (tup, a, b, part)
                    r = self.rowidx.get(key)
                    if r is None:
                        r = self.rowidx[key] = len(self.rowidx)
                    self.ent[(r, j)] = self.ent.get((r, j), 0.0) + x

    def add_rhs(self, h, premult=False, ex=Z0):
        """h: {tuple: poly}/DENS^ex (premult: h already multiplied by (s4phi - s4eta)) -> column of -S4D h in equation normalisation."""
        j = self.ncol + self.next
        self.next += 1
        for t, P in h.items():
            R = rto((P if premult else pmul(P, S4D), ex), self.EX)
            self.put(t, pscale(R, -1), j)
        return j

    def matrix(self):
        keys = list(self.ent.keys())
        r = [k[0] for k in keys]; c = [k[1] for k in keys]; v = [self.ent[k] for k in keys]
        return sp.csc_matrix((v, (r, c)), shape=(len(self.rowidx), self.ncol + self.next))


def analyse(S, srcs, tol=1e-10, extra_unknown=(), quiet=False):
    M = S.matrix()
    idx = list(range(S.ncol)) + list(extra_unknown)
    A = M[:, idx]
    nrm = np.sqrt(np.asarray(A.multiply(A).sum(axis=0)).ravel())
    sc = 1 / np.where(nrm > 0, nrm, 1)
    A = A @ sp.diags(sc)
    N = (A.T @ A).toarray(); w, Vv = np.linalg.eigh(N); pos = w > tol * w[-1]
    print("unknowns", len(idx), "rows", A.shape[0], "nullity", (~pos).sum(), "gap %.2e %.2e" % (w[pos][0] / w[-1], abs(w[~pos]).max() / w[-1] if (~pos).any() else 0), flush=True)
    res = {}
    for name, jb in srcs.items():
        b = M[:, jb].toarray().ravel()
        x = Vv[:, pos] @ ((Vv[:, pos].T @ (A.T @ b)) / w[pos])
        r = A @ x - b
        res[name] = (x * sc, r, np.linalg.norm(r) / np.linalg.norm(b))
        if not quiet:
            print("  %-8s rel resid %.3e" % (name, res[name][2]), flush=True)
    return res, Vv[:, ~pos] * sc[:, None], idx


def lift(h):
    """two-family word function {(w1,w2): P} -> four-family"""
    return {(a, b, '', ''): P for (a, b), P in h.items()}
