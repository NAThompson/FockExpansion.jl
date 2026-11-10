# Full two-variable polylogarithm class: integrable words (symbols) over the alphabet
#   phi-family  f0 fs fc fp fm   : dphi, dlog sin(phi), cos(phi), sin(phi+pi/4), cos(phi+pi/4)
#   eta-family  e0 es ec ep em
#   psi-family  ps pc pp pm      : dlog d, sigma, r2, r1          (psi = phi + eta)
#   chi-family  xs xc            : dlog h = sqrt(1+v), xi         (chi = phi - eta)     [optional xp xm: sqrt(1 -+ g)... not included]
# Functions = iterated integrals of integrable words; basis B_n built recursively inside B_{n-1} (x) letters.
# psi = sum_b P_b F_b,  P_b Laurent polynomials / (s^J c^Jc g^K);  E psi = -(s4phi - s4eta) h, equations per basis function.
from wordpde4 import *

ALPH = [('f', a) for a in '0scpm'] + [('e', a) for a in '0scpm'] + [('p', a) for a in 'scpm'] + [('x', a) for a in 'sc']
FAM = {'f': 0, 'e': 1, 'p': 2, 'x': 3}
ZR = ({}, Z0)


def letter_derivs(l):
    f = FAM[l[0]]
    L = LETTERS[f][l[1]]
    out = []
    for i in (0, 1):
        sg = SGN[f][i]
        out.append((pscale(L[0], sg), L[1]) if sg else ZR)
    return out


LD = [letter_derivs(l) for l in ALPH]
NL = len(ALPH)


def radd_list(lst, EX):
    P = {}
    for R, c in lst:
        if R[0]:
            P = padd(P, rto(R, EX), c)
    return P


def wedge_poly(a, b, EX):
    """(a_phi b_eta - a_eta b_phi) over DENS^EX"""
    return radd_list([(rmul(LD[a][0], LD[b][1]), 1), (rmul(LD[a][1], LD[b][0]), -1)], EX)


def float_kernel(cols, tol=1e-9):
    rows = {}
    for R in cols:
        for k in R:
            rows.setdefault(k, len(rows))
    M = np.zeros((2 * len(rows), len(cols)))
    for j, R in enumerate(cols):
        for k, v in R.items():
            M[2 * rows[k], j] = v.real; M[2 * rows[k] + 1, j] = v.imag
    M = M[np.abs(M).sum(axis=1) > 0]
    if M.shape[0] == 0:
        return np.eye(len(cols))
    u, s, vt = np.linalg.svd(M, full_matrices=True)
    r = (s > tol * s[0]).sum()
    return vt[r:]


class Basis:
    """B[n]: list of basis elements; each element of weight n >= 1 is a dict {(k, a): coef}: sum coef * (B[n-1][k] (x) letter a)."""

    def __init__(self, wmax, exact=True, first=None):
        WEX = (1, 1, 2, 2, 2)
        first = range(NL) if first is None else first
        self.B = [[{}], [{(0, a): 1.0} for a in first]]
        self.words = [[{(): 1.0}], [{(a,): 1.0} for a in first]]
        self.wp = None   # explicit word expansions
        wp = self.wp = {(a, b): wedge_poly(a, b, WEX) for a in range(NL) for b in range(NL)}
        for n in range(2, wmax + 1):
            prev = self.words[n - 1]
            # candidates: prev[k] (x) c ; constraint: for each prefix (length n-2) the last two letters integrable
            cols = []
            for k in range(len(prev)):
                for c in range(NL):
                    R = {}
                    for w, coef in prev[k].items():
                        pre, b = w[:-1], w[-1]
                        P = wp[(b, c)]
                        for key, v in P.items():
                            kk = (pre, key)
                            R[kk] = R.get(kk, 0) + coef * v
                    cols.append({kk: v for kk, v in R.items() if abs(v) > 1e-13})
            if exact:
                vecs = exact_kernel(cols)
                vecs = [{j: v for j, v in vec.items()} for vec in vecs]
            else:
                K = float_kernel(cols)
                vecs = [{j: v for j, v in enumerate(row) if abs(v) > 1e-12} for row in K]
            Bn, Wn = [], []
            for vec in vecs:
                el = {(j // NL, j % NL): v for j, v in vec.items()}
                wd = {}
                for (k, c), v in el.items():
                    for w, coef in prev[k].items():
                        wd[w + (c,)] = wd.get(w + (c,), 0) + v * coef
                Bn.append(el); Wn.append({w: v for w, v in wd.items() if abs(v) > 1e-13})
            self.B.append(Bn); self.words.append(Wn)

    def find(self, word_fn, n):
        """coordinates of a word-space vector {word: coef} in B[n] (least squares, must be exact)."""
        idx = {}
        for wd in self.words[n]:
            for w in wd:
                idx.setdefault(w, len(idx))
        for w in word_fn:
            assert w in idx, ("word not in span", w)
        M = np.zeros((len(idx), len(self.words[n])))
        for j, wd in enumerate(self.words[n]):
            for w, v in wd.items():
                M[idx[w], j] = v
        y = np.zeros(len(idx))
        for w, v in word_fn.items():
            y[idx[w]] = v
        x, *_ = np.linalg.lstsq(M, y, rcond=None)
        assert np.linalg.norm(M @ x - y) < 1e-9 * max(1, np.linalg.norm(y)), "not integrable / not in span"
        return {j: v for j, v in enumerate(x) if abs(v) > 1e-11}


class SystemS:
    def __init__(self, basis, wmax, deg, J=0, Jc=0, K=0, J4=0, verbose=True, pairtop=False):
        self.basis, self.wmax = basis, wmax
        self.pairtop = pairtop
        self.J, self.Jc, self.K = J, Jc, K
        self.EX = EX = (J4 + 1, J4 + 1, J + 2, Jc + 2, K + 2)
        self.ex0 = ex0 = (J4, J4, J, Jc, K)
        self.mono = monobasis(deg + J + Jc + K + 2 * J4)
        empty = ('', '', '', '')
        self.Epoly = lambda B: Efun({empty: [(B, ex0)]}, EX).get(empty, {})
        kc = [self.Epoly(B) for B in self.mono]
        self.top = []
        for vec in exact_kernel(kc):
            P = {}
            for j, c in vec.items():
                P = padd(P, self.mono[j], c)
            self.top.append(P)
        # per coefficient polynomial: E, Op1_a, M_ab
        s4 = [(S4P, Z0), (S4E, Z0)]
        sgn = (1, -1)

        def op1(B, a):
            R = (B, ex0)
            lst = []
            for i in (0, 1):
                if LD[a][i][0]:
                    sa = rmul_den(LD[a][i], i) if LD[a][i][1][i] else rmul(LD[a][i], s4[i])
                    lst.append((rmul(rderiv(R, i), sa), 2 * sgn[i]))
                    lst.append((rmul(R, rderiv(sa, i)), sgn[i]))
            return radd_list(lst, EX)

        def m2(B, a, b):
            R = (B, ex0)
            lst = []
            for i in (0, 1):
                if LD[a][i][0] and LD[b][i][0]:
                    lst.append((rmul_den(rmul(rmul(R, LD[a][i]), LD[b][i]), i), sgn[i]))
            return radd_list(lst, EX)

        self.ncol = 0
        self.colinfo = []   # (weight, basis index, poly)
        self.rowidx = {}
        self.ent = {}
        self.next = 0
        B = list(basis.B[:wmax + 1])
        if pairtop:      # top level: all (B[wmax-1] element) (x) letter, integrability imposed by extra rows
            B = B[:wmax] + [[{(k, c): 1.0} for k in range(len(B[wmax - 1])) for c in range(NL)]]
        for n in range(wmax + 1):
            polys = self.top if n == wmax else self.mono
            cache = [(self.Epoly(P) if n < wmax else {}, [op1(P, a) for a in range(NL)] if n >= 1 else None,
                      {(a, b): m2(P, a, b) for a in range(NL) for b in range(NL)} if n >= 2 else None) for P in polys]
            for bi, el in enumerate(B[n]):
                # strip structure
                s1 = {}                      # a -> {k: coef}
                for (k, a), v in el.items():
                    s1.setdefault(a, {})[k] = v
                for pi, P in enumerate(polys):
                    j = self.ncol; self.ncol += 1
                    self.colinfo.append((n, bi, P))
                    EP, O1, M2 = cache[pi]
                    self.put((n, bi), EP, j, 1.0)
                    if pairtop and n == wmax:
                        (k, c), = el.keys()
                        for wd, coef in basis.words[n - 1][k].items():
                            self.put(('int', pi, wd[:-1]), basis.wp[(wd[-1], c)], j, coef)
                    if n >= 1:
                        for a, d in s1.items():
                            for k, v in d.items():
                                self.put((n - 1, k), O1[a], j, v)
                                if n >= 2:
                                    for (k2, a2), v2 in B[n - 1][k].items():
                                        self.put((n - 2, k2), M2[(a2, a)], j, v * v2)
            if verbose:
                print("weight", n, "basis", len(B[n]), "cols so far", self.ncol, flush=True)

    def put(self, key0, R, j, c):
        for (a, b), v in R.items():
            if a < 0 or (a == 0 and b < 0):
                continue
            for part, x in ((0, v.real), (1, v.imag)):
                if abs(x) > 1e-13:
                    key = (key0, a, b, part)
                    r = self.rowidx.get(key)
                    if r is None:
                        r = self.rowidx[key] = len(self.rowidx)
                    self.ent[(r, j)] = self.ent.get((r, j), 0.0) + c * x

    def add_rhs(self, h, premult=False, ex=Z0):
        """h: list of (weight, {basis index: coef}, poly) -> column of -S4D h."""
        j = self.ncol + self.next
        self.next += 1
        for n, coords, P in h:
            R = pscale(rto((P if premult else pmul(P, S4D), ex), self.EX), -1)
            for bi, c in coords.items():
                self.put((n, bi), R, j, c)
        return j

    def matrix(self):
        keys = list(self.ent.keys())
        r = [k[0] for k in keys]; c = [k[1] for k in keys]; v = [self.ent[k] for k in keys]
        return sp.csc_matrix((v, (r, c)), shape=(len(self.rowidx), self.ncol + self.next))


LIDX = {l: i for i, l in enumerate(ALPH)}


def word4_to_sym(basis, h):
    """four-family word function {(w1,w2,w3,w4): P} -> list of (weight, coords, P): product of one-variable iterated integrals
    = shuffle of the words (as words over ALPH)."""
    out = []
    for tup, P in h.items():
        ws = [[LIDX[(f, a)] for a in w] for f, w in zip('fepx', tup)]
        acc = {(): 1.0}
        for w in ws:
            new = {}
            for u, c in acc.items():
                for sh in shuffles(u, tuple(w)):
                    new[sh] = new.get(sh, 0) + c
            acc = new
        n = sum(map(len, tup))
        out.append((n, basis.find(acc, n) if n else {0: 1.0}, P))
    return out


def shuffles(u, v):
    if not u:
        yield v; return
    if not v:
        yield u; return
    for s in shuffles(u[:-1], v):
        yield s + (u[-1],)
    for s in shuffles(u, v[:-1]):
        yield s + (v[-1],)
