"""Audit of Theorem 2 step 4 / section 1 "Exact symmetries": the Weyl symbol G(L), converted to the README's
left-symbol convention  A o B = sum_g ((-i)^|g|/g!) d_p^g A d_q^g B,  commutes with h = T - E + V order by order.
  g_left = sum_k ((sigma i/2)^k / k!) (d_q.d_p)^k G(L),   sigma = -1 expected (sigma = +1 run as a control that must FAIL).
Graded pieces of  h o g - g o h  (n = number of extra q-degrees lost):
  T-part(n) = -i D g_n - (1/2) Lap_q g_{n-1},      V-part(n) = - sum_{k+|g|=n, |g|>=1} ((-i)^|g|/g!) d_p^g g_k d_q^g V.
Run: ~/.venvs/sao/bin/python a3_weyl.py > out_a3_weyl.txt
"""
import itertools, random
import sympy as sp
import mpmath as mp
from core import q1, q2, p1, p2, QS, PS, XS, Lvec

mp.mp.dps = 30
random.seed(5)
Z1, Z2, lam = sp.Rational(2), sp.Rational(3, 2), sp.Rational(-4, 5)
V = -Z1 / sp.sqrt(q1.dot(q1)) - Z2 / sp.sqrt(q2.dot(q2)) + lam / sp.sqrt((q1 - q2).dot(q1 - q2))
Lx, Ly, Lz = Lvec
NMAX = 3


def qp(e):
    return sum(sp.diff(e, QS[i], PS[i]) for i in range(6))


def multi(n):
    for c in itertools.combinations_with_replacement(range(6), n):
        g = [c.count(i) for i in range(6)]
        yield g


def dmulti(e, vars_, g):
    for v, k in zip(vars_, g):
        if k:
            e = sp.diff(e, v, k)
    return e


dV = {tuple(g): dmulti(V, QS, g) for n in range(1, NMAX + 1) for g in multi(n)}


def pieces(G, sigma):
    gk = [G]
    for k in range(1, NMAX + 1):
        gk.append(sigma * sp.I / 2 / k * qp(gk[-1]))
    out = []
    for n in range(0, NMAX + 1):
        Tn = -sp.I * sum(PS[i] * sp.diff(gk[n], QS[i]) for i in range(6))
        if n >= 1:
            Tn += -sp.Rational(1, 2) * sum(sp.diff(gk[n - 1], x, 2) for x in QS)
        Vn = 0
        for m in range(1, n + 1):
            k = n - m
            for g in multi(m):
                fac = sp.Integer(1)
                for x in g:
                    fac *= sp.factorial(x)
                d = dmulti(gk[k], PS, g)
                if d != 0:
                    Vn += -((-sp.I) ** m) / fac * d * dV[tuple(g)]
        out.append((Tn, Vn))
    return out


def num(e, pts):
    f = sp.lambdify(XS, e, "mpmath")
    return max(abs(f(*pt)) for pt in pts)


pts = [[mp.mpc(random.randint(-20, 20), random.randint(-20, 20)) / random.randint(5, 11) for _ in range(12)] for _ in range(2)]
Gs = {"Lx^2 Ly + Lz^3 + Lx Ly Lz (polynomial)": Lx**2 * Ly + Lz**3 + Lx * Ly * Lz,
      "1/Lz": 1 / Lz}
# G = sqrt(L.L) was tried and abandoned: the symbolic third derivatives did not finish in ten minutes.
for name, G in Gs.items():
    for sigma in (-1, 1):
        res = pieces(G, sigma)
        s = f"  G = {name}, sigma = {sigma:+d}: "
        for n, (Tn, Vn) in enumerate(res):
            s += f" n={n}: T {mp.nstr(num(Tn, pts), 2)} V {mp.nstr(num(Vn, pts), 2)};"
        print(s, flush=True)
        scale = num(sp.diff(G, QS[0], PS[1]), pts)
    print(f"     (size of a typical second derivative of G at the test points: {mp.nstr(scale, 3)})")
