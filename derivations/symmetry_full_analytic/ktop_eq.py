"""Helper for ktop.py: the twisted top-order equation of sector intertwiners and exact jet counts.

Top symbol sigma (N_B x N_A, homogeneous of degree k in xi = (xi_x, xi_y, xi_z)) of an intertwiner H_B D = R H_A.
Composition of symbols (H_sec = -1/2 [g^{ij} d_i d_j + 6 d_x + 6 d_y] 1 + C_sec + (V - E), C_sec constant first order):
   order k+2:  R_k = sigma;
   order k+1:  E[sigma] := -1/2 {g, sigma} + C_B(xi) sigma - sigma C_A(xi)  =  1/2 g (sigma_{k-1} - R_{k-1})  == 0 mod g,
   {g, s} = sum_i (dg/dxi_i ds/dx_i - dg/dx_i ds/dxi_i),  g = 4x xi_x^2 + 4y xi_y^2 + (x+y) xi_z^2 + 4z xi_x xi_z + 4z xi_y xi_z
(the scalar terms 6 d_x + 6 d_y cancel; V and E do not enter).  sigma is taken reduced (degree <= 1 in xi_x); E has
degree <= 2 in xi_x and  4x E == 4x E0 + 4x E1 xi_x - E2 (4y xi_y^2 + (x+y) xi_z^2 + 4z xi_x xi_z + 4z xi_y xi_z)  mod g.
Unknown coefficients = power series about an integer base point, truncated at degree D; equations = all Taylor
coefficients of degree <= D - 1 (each involves unknowns of degree <= D only: none is truncated).  Integer matrix.
"""
import itertools
import sympy as sp
from flint import nmod_mat, fmpz_mat

X, Y, Z = sp.symbols("x y z")
XI = sp.symbols("xi_x xi_y xi_z")
G = 4 * X * XI[0]**2 + 4 * Y * XI[1]**2 + (X + Y) * XI[2]**2 + 4 * Z * XI[0] * XI[2] + 4 * Z * XI[1] * XI[2]
CS = {  # C[j][k] = {variable index: coefficient}   (../symmetry_full/sector_operators.py, verified there)
    "S": [[{}]],
    "Po": [[{0: -2}, {2: -1}], [{2: -1}, {1: -2}]],
    "Pe": [[{0: -2, 1: -2}]],
    "De": [[{0: -4}, {2: -1}, {}], [{2: -2}, {0: -2, 1: -2}, {2: -2}], [{}, {2: -1}, {1: -4}]],
    "Do": [[{0: -4, 1: -2}, {2: -1}], [{2: -1}, {0: -2, 1: -4}]],
}


def Csym(name):
    C = CS[name]
    return sp.Matrix(len(C), len(C), lambda j, k: sum(c * XI[v] for v, c in C[j][k].items()))


def pb(a, b):
    return sum(sp.diff(a, XI[i]) * sp.diff(b, (X, Y, Z)[i]) - sp.diff(a, (X, Y, Z)[i]) * sp.diff(b, XI[i]) for i in range(3))


def top_residual(A, B, sig):
    """E[sigma] for an explicit matrix sigma(x, y, z; xi) (sympy)"""
    return (-sp.Rational(1, 2) * sig.applyfunc(lambda e: pb(G, e)) + Csym(B) * sig - sig * Csym(A))


def reduce_mod_g(e):
    """4x-pseudo-remainder modulo g in xi_x, repeated until the degree in xi_x is <= 1 (e polynomial in xi)"""
    tail = G - 4 * X * XI[0]**2
    P = sp.Poly(sp.expand(e), XI[0])
    while P.degree() >= 2:
        d = P.degree()
        lead = P.coeff_monomial(XI[0]**d)
        P = sp.Poly(sp.expand(4 * X * (P.as_expr() - lead * XI[0]**d) - lead * XI[0]**(d - 2) * tail), XI[0])
    return P.as_expr()


def red_monos(k):
    return [(a, b, k - a - b) for a in (0, 1) for b in range(k - a + 1)]


def monos3(D):
    return [m for d in range(D + 1) for m in itertools.product(range(d + 1), repeat=3) if sum(m) == d]


class TopSystem:
    def __init__(self, A, B, k, D, pt=(2, 3, 1)):
        self.A, self.B, self.k, self.D = A, B, k, D
        nA, nB = len(CS[A]), len(CS[B])
        rm = red_monos(k)
        # symbols for s_{e, mu} and first derivatives
        S = {}
        for e in range(nA * nB):
            for mi, mu in enumerate(rm):
                for j in range(4):
                    S[(e, mi, j)] = sp.Symbol(f"s_{e}_{mi}_{j}")
        dsub = {}

        def sigma(j):  # j = 0: sigma; j = 1..3: d sigma / d x_j
            return sp.Matrix(nB, nA, lambda r, c: sum(S[(r * nA + c, mi, j)] * XI[0]**mu[0] * XI[1]**mu[1] * XI[2]**mu[2]
                                                       for mi, mu in enumerate(rm)))
        s0, sd = sigma(0), [sigma(1), sigma(2), sigma(3)]
        xs = (X, Y, Z)
        E = sp.zeros(nB, nA)
        for r in range(nB):
            for c in range(nA):
                e = s0[r, c]
                br = sum(sp.diff(G, XI[i]) * sd[i][r, c] - sp.diff(G, xs[i]) * sp.diff(e, XI[i]) for i in range(3))
                E[r, c] = -sp.Rational(1, 2) * br
        E = E + Csym(B) * s0 - s0 * Csym(A)
        u = sp.symbols("u v w")
        shift = {X: pt[0] + u[0], Y: pt[1] + u[1], Z: pt[2] + u[2]}
        syms = list(S.values())
        inv = {v: key for key, v in S.items()}
        # terms[(entry, nu)] = list of (unknown key, {delta: integer coeff})
        self.eqs = []
        for r in range(nB):
            for c in range(nA):
                red = sp.expand(2 * reduce_mod_g(E[r, c]))
                P = sp.Poly(red, *XI)
                for nu, coef in P.terms():
                    Q = sp.Poly(coef, *syms)
                    terms = []
                    for mon, cc in Q.terms():
                        assert sum(mon) == 1
                        key = inv[syms[mon.index(1)]]
                        cp = sp.Poly(sp.expand(cc.subs(shift)), *u)
                        terms.append((key, {m: int(v) for m, v in cp.terms()}))
                    self.eqs.append(terms)
        self.nunk = nA * nB * len(rm)
        self.mon = monos3(D)
        self.midx = {m: i for i, m in enumerate(self.mon)}
        nm = len(self.mon)
        self.ncols = self.nunk * nm
        self.coldeg = [sum(self.mon[i % nm]) for i in range(self.ncols)]
        rows = []
        for terms in self.eqs:
            for gam in monos3(D - 1):
                row = {}
                for (e, mi, j), cp in terms:
                    base = (e * len(rm) + mi) * nm
                    for dl, cv in cp.items():
                        if any(dl[i] > gam[i] for i in range(3)):
                            continue
                        beta = [gam[i] - dl[i] for i in range(3)]
                        f = 1
                        if j:
                            beta[j - 1] += 1
                            f = beta[j - 1]
                        col = base + self.midx[tuple(beta)]
                        row[col] = row.get(col, 0) + cv * f
                if row:
                    rows.append(row)
        self.rows = rows

    def _mat(self, cols, p):
        cmap = {c: i for i, c in enumerate(cols)}
        M = nmod_mat(len(self.rows), len(cols), p) if p else fmpz_mat(len(self.rows), len(cols))
        for i, row in enumerate(self.rows):
            for c, v in row.items():
                if c in cmap:
                    M[i, cmap[c]] = v % p if p else v
        return M

    def count(self, J0, p=2147483629):
        """(#low, #high, rank M, rank M_high).  p = 0: exact over Q (fmpz_mat.rank)."""
        allc = list(range(self.ncols))
        high = [c for c in allc if self.coldeg[c] > J0]
        rk = self._mat(allc, p).rank()
        rh = self._mat(high, p).rank()
        return self.ncols - len(high), len(high), rk, rh


if __name__ == "__main__":
    import sys, time
    A, B, k = sys.argv[1], sys.argv[2], int(sys.argv[3])
    for D in map(int, sys.argv[4:]):
        t = time.time()
        s = TopSystem(A, B, k, D)
        lo, hi, rk, rh = s.count(2 * k)
        print(A, B, k, D, len(s.rows), s.ncols, "low", lo, "high", hi, "rank", rk, "rank_high", rh,
              "full" if rh == hi else "NOTFULL", "nullity", s.ncols - rk, "jets", lo - (rk - rh), f"{time.time()-t:.1f}s", flush=True)
