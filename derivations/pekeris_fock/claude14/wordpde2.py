# As wordpde.py, but the coefficients are Laurent polynomials divided by s^J g^K,
#   s = sin(alpha) = cos(2phi+2eta),  g = sin(beta) = sin(2phi-2eta).   Equations are multiplied by MFAC s^(J+2) g^(K+2).
from wordpde import *
import numpy as np, scipy.sparse as sp

G_ = sinp(1, -1)
DS = (dphi(S_), deta(S_)); DG = (dphi(G_), deta(G_))
DER = (dphi, deta)


def ppow(P, n):
    R = dict(ONE)
    for _ in range(n):
        R = pmul(R, P)
    return R


def rd(R, i):
    """derivative (i = 0: phi, 1: eta) of num/(s^j g^k) -> (num', j+1, k+1)"""
    num, j, k = R
    t = pmul(pmul(DER[i](num), S_), G_)
    if j:
        t = padd(t, pmul(pmul(num, DS[i]), G_), -j)
    if k:
        t = padd(t, pmul(pmul(num, S_), DG[i]), -k)
    return (t, j + 1, k + 1)


def rmul(R, P):
    return (pmul(R[0], P), R[1], R[2])


def rto(R, J, K):
    num, j, k = R
    assert j <= J and k <= K
    return pmul(pmul(num, ppow(S_, J - j)), ppow(G_, K - k))


class System2:
    def __init__(self, wmax, deg, J=0, K=0, regular=True, topbasis=None, verbose=False):
        self.J, self.K, self.wmax, self.deg = J, K, wmax, deg
        W = words(wmax, regular)
        self.pairs = [(a, b) for a in W for b in W if len(a) + len(b) <= wmax]
        self.pairset = set(self.pairs)
        self.mono = monobasis(deg + J + K)
        if topbasis is None:
            topbasis = self.kernelE()
        self.topbasis = topbasis
        self.cols = []
        for u in self.pairs:
            basis = topbasis if len(u[0]) + len(u[1]) == wmax else self.mono
            for B in basis:
                self.cols.append((u, B))
        self.ncol = len(self.cols)
        self.next = 0
        self.rowidx = {}
        self.ent = {}
        cache = {}
        for j, (u, B) in enumerate(self.cols):
            key = (u[0][-2:], u[1][-2:], id(B))
            if key not in cache:
                cache[key] = self.apply_tail(u, B)
            for (c1, c2), R in cache[key].items():
                uu = (u[0][:len(u[0]) - c1], u[1][:len(u[1]) - c2])
                self.put(uu, R, j)

    def kernelE(self):
        from fractions import Fraction
        rows = {}
        cols = []
        for B in self.mono:
            R = self.finish(self.Erat((B, self.J, self.K)))
            cols.append(R)
            for k in R:
                rows.setdefault(k, len(rows))
        n = len(cols)
        M = [[Fraction(0)] * n for _ in range(2 * len(rows))]
        for j, R in enumerate(cols):
            for k, v in R.items():
                M[2 * rows[k]][j] = Fraction(v.real); M[2 * rows[k] + 1][j] = Fraction(v.imag)
        M = [r for r in M if any(r)]
        piv = []
        r = 0
        for c in range(n):
            p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
            if p is None:
                continue
            M[r], M[p] = M[p], M[r]
            pv = M[r][c]
            M[r] = [x / pv for x in M[r]]
            for i in range(len(M)):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [x - f * y for x, y in zip(M[i], M[r])]
            piv.append(c); r += 1
        free = [c for c in range(n) if c not in piv]
        out = []
        for f in free:
            vec = [Fraction(0)] * n
            vec[f] = Fraction(1)
            for i, c in enumerate(piv):
                vec[c] = -M[i][f]
            den = 1
            from math import lcm
            for x in vec:
                den = lcm(den, x.denominator)
            P = {}
            for c, B in zip(vec, self.mono):
                if c != 0:
                    P = padd(P, B, float(c * den))
            out.append(P)
        return out

    def Erat(self, R):
        J, K = self.J, self.K
        t1 = rd(rmul(rd(R, 0), S4P), 0)
        t2 = rd(rmul(rd(R, 1), S4E), 1)
        return (padd(padd(t1[0], t2[0], -1), rto(rmul(R, S4D), J + 2, K + 2), 32), J + 2, K + 2)

    def finish(self, R):
        return rto(R, self.J + 2, self.K + 2)

    def apply_tail(self, u, P):
        """{(c1, c2): poly}: contribution to the equation of the pair with c1 (c2) letters stripped from u1 (u2)."""
        J, K = self.J, self.K
        u1, u2 = u
        R = (P, J, K)
        out = {(0, 0): pmul(MFAC, self.finish(self.Erat(R)))}
        if u1:
            a = u1[-1]
            t = padd(pscale(self.finish(rmul(rd(R, 0), QP[a])), 2), self.finish(rmul(R, DQP[a])))
            out[(1, 0)] = pmul(MFAC, t)
            if len(u1) >= 2:
                out[(2, 0)] = pmul(S4E, self.finish(rmul(R, pmul(QP[a], QP[u1[-2]]))))
        if u2:
            b = u2[-1]
            t = padd(pscale(self.finish(rmul(rd(R, 1), QE[b])), 2), self.finish(rmul(R, DQE[b])))
            out[(0, 1)] = pscale(pmul(MFAC, t), -1)
            if len(u2) >= 2:
                out[(0, 2)] = pscale(pmul(S4P, self.finish(rmul(R, pmul(QE[b], QE[u2[-2]])))), -1)
        return out

    def rowsof(self, uu, R):
        for (a, b), v in R.items():
            if a < 0 or (a == 0 and b < 0):
                continue
            for part, x in ((0, v.real), (1, v.imag)):
                if abs(x) > 1e-14:
                    key = (uu, a, b, part)
                    r = self.rowidx.get(key)
                    if r is None:
                        r = self.rowidx[key] = len(self.rowidx)
                    yield r, x

    def put(self, uu, R, j):
        for r, x in self.rowsof(uu, R):
            self.ent[(r, j)] = self.ent.get((r, j), 0.0) + x

    def add_column(self, srcpolys):
        """srcpolys {pair: poly in equation normalisation}"""
        j = self.ncol + self.next
        self.next += 1
        for uu, R in srcpolys.items():
            assert uu in self.pairset, uu
            self.put(uu, R, j)
        return j

    def rhs(self, h, premult=False, j=0, k=0):
        """h {pair: poly}/(s^j g^k) -> equation-normalised  -MFAC S4D h s^(J+2) g^(K+2)."""
        den = pmul(ppow(S_, self.J + 2 - j), ppow(G_, self.K + 2 - k))
        return {u: pscale(pmul(pmul(MFAC, den), P if premult else pmul(S4D, P)), -1) for u, P in h.items()}

    def matrix(self):
        keys = list(self.ent.keys())
        r = [k[0] for k in keys]; c = [k[1] for k in keys]; v = [self.ent[k] for k in keys]
        return sp.csc_matrix((v, (r, c)), shape=(len(self.rowidx), self.ncol + self.next))


def analyse(S, srcs, tol=1e-10, extra_unknown=(), quiet=False):
    """float solvability analysis. srcs {name: column index}; extra_unknown: column indices treated as unknowns."""
    M = S.matrix()
    idx = list(range(S.ncol)) + list(extra_unknown)
    A = M[:, idx]
    sc = 1 / np.sqrt(np.asarray(A.multiply(A).sum(axis=0)).ravel())
    A = A @ sp.diags(sc)
    N = (A.T @ A).toarray(); w, Vv = np.linalg.eigh(N); pos = w > tol * w[-1]
    print("unknowns", len(idx), "rows", A.shape[0], "nullity", (~pos).sum(), "gap %.2e %.2e" % (w[pos][0] / w[-1], w[~pos][-1] / w[-1] if (~pos).any() else 0))
    res = {}
    for name, jb in srcs.items():
        b = M[:, jb].toarray().ravel()
        x = Vv[:, pos] @ ((Vv[:, pos].T @ (A.T @ b)) / w[pos])
        r = A @ x - b
        res[name] = (x * sc, r, np.linalg.norm(r) / np.linalg.norm(b))
        if not quiet:
            print("  %-8s rel resid %.3e" % (name, res[name][2]))
    return res, Vv[:, ~pos] * sc[:, None], idx
