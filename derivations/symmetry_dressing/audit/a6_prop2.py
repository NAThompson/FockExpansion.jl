"""(f) Proposition 2 recomputed from the audit's own R2 tables (Cartesian, pi -> symbol P)."""
import pickle, itertools, sympy as sp
from aud_core import r1, r2, r12
Z1, Z2, lam = sp.symbols("Z1 Z2 lam"); P = sp.Symbol("P")
store = pickle.load(open("a2_store.pkl", "rb"))
X = sp.symbols("x1:4"); Y = sp.symbols("y1:4"); QQ = (X, Y)
A, B, Cc = sum(a*a for a in X), sum(b*b for b in Y), sum(a*b for a, b in zip(X, Y))
def cart(f):
    f = sp.expand(sp.sympify(f).subs(sp.pi, P))
    return sp.expand(f.subs({r12: sp.sqrt(A + B - 2*Cc), r1: sp.sqrt(A), r2: sp.sqrt(B)}))
Q = cart(store["1"][2])
Rq = {0: tuple(cart(c) for c in store["q1"][2]), 1: tuple(cart(c) for c in store["q2"][2])}
def R2lin(h):
    return sp.expand(sum(sp.diff(h, QQ[a][j]) * (X[j]*Rq[a][0] + Y[j]*Rq[a][1]) for a in range(2) for j in range(3)))
lap6 = lambda F: sp.expand(sum(sp.diff(F, v, 2) for v in X + Y))
print("R2 1, R2 q1_1, R2 q2_1 harmonic in R^6:", lap6(Q) == 0, lap6(R2lin(X[0])) == 0, lap6(R2lin(Y[0])) == 0)
alpha = sp.diff(Q, X[0], Y[0]); beta = sp.diff(Q, X[0], 2)/2
print("alpha^2 + 4 beta^2 =", sp.factor(alpha**2 + 4*beta**2))
# d = -1
a_, b_ = sp.symbols("a b")
e1 = sp.expand(a_*sp.diff(Q, X[0]) + b_*sp.diff(Q, Y[0]))
Mtr = sp.Matrix([[sp.diff(e1, X[0], a_), sp.diff(e1, X[0], b_)], [sp.diff(e1, Y[0], a_), sp.diff(e1, Y[0], b_)]])
print("d=-1: det of (a,b) -> [a d1 + b d2, R2]1 :", sp.factor(Mtr.det()), "(= -(alpha^2+4beta^2):", sp.simplify(Mtr.det() + alpha**2 + 4*beta**2) == 0, ")")
# d = 0: stabilizer of Q in so(6): generators E_{uv} = z_u d_v - z_v d_u
z = X + Y
gens = [(u, v) for u in range(6) for v in range(u + 1, 6)]
cs = sp.symbols("c0:15")
YQ = sp.expand(sum(c*(z[u]*sp.diff(Q, z[v]) - z[v]*sp.diff(Q, z[u])) for c, (u, v) in zip(cs, gens)))
eqs = sp.Poly(YQ, *z).coeffs()
for sub, lbl in (({Z1: 2, Z2: 2, lam: 1}, "Z1=Z2"), ({Z1: 2, Z2: sp.Rational(3, 7), lam: 1}, "generic"), ({Z1: 1, Z2: 0, lam: 1}, "Z2=0")):
    Ms = sp.Matrix([[sp.diff(e, c) for c in cs] for e in eqs]).subs(sub)
    print(f"d=0: dim stabilizer of R2 1 in so(6) at {lbl}: {15 - Ms.rank()}  (so(3)+so(3) has 6)")
Mm = [[beta, alpha/2], [alpha/2, -beta]]
def W(i, f):
    j, k = (i + 1) % 3, (i + 2) % 3
    return sp.expand(sum(Mm[a][b]*(QQ[a][j]*sp.diff(f, QQ[b][k]) - QQ[a][k]*sp.diff(f, QQ[b][j])) for a in range(2) for b in range(2)))
print("     W^(M)_1 (R2 1) =", W(0, Q))
comm = sp.factor(W(0, R2lin(X[0])) - R2lin(W(0, X[0])))
pred = -lam**2*(P-2)*(X[1]*Y[2]-X[2]*Y[1])*(((P-4)*(Z1**2+Z2**2)+(22*P-56)*Z1*Z2)*X[0]-((P+4)*Z1**2+(3*P-4)*Z2**2)*Y[0])/(90*P**2)
print("     [W^(M)_1, R2] q1_1 equals the README formula:", sp.expand(comm - pred) == 0)
print("     its y1-coefficient (pi+4) Z1^2 + (3pi-4) Z2^2 is positive definite: no real zero except Z = 0")
# rotation control
Lrot = lambda f: sp.expand(sum(QQ[a][1]*sp.diff(f, QQ[a][2]) - QQ[a][2]*sp.diff(f, QQ[a][1]) for a in range(2)))
print("     control [L_1, R2] q1_2 =", sp.expand(Lrot(R2lin(X[1])) - R2lin(Lrot(X[1]))))
# d = 1
rho2 = A + B
TK = [sp.expand(8*v*Q - rho2*sp.diff(Q, v) - 4*R2lin(v)) for v in X + Y]
print("d=1: [K_mu, R2]1 harmonic:", all(lap6(t) == 0 for t in TK))
mon = sorted({m for t in TK for m in sp.Poly(t, *z).monoms()})
col = lambda t: [sp.Poly(t, *z).coeff_monomial(m) for m in mon]
two = sp.Matrix([col(TK[0]), col(TK[3])]).T        # same spatial index: by so(3)-covariance the kernel is W (x) C^3
two = (two * P / lam).applyfunc(sp.expand)
minors = [sp.factor(two[i, 0]*two[j, 1] - two[i, 1]*two[j, 0]) for i, j in itertools.combinations(range(two.rows), 2)]
minors = [m for m in minors if m != 0]
g = 0
for m in minors: g = sp.gcd(g, sp.numer(sp.together(m)))
print(f"     {len(minors)} non-zero 2x2 minors (binary quadratics in Z1, Z2 over Q(P)); gcd =", sp.factor(g))
# a direct pair with coprime content: resultant in Z1 at Z2 = 1 and the axis Z2 = 0
found = False
for m1, m2 in itertools.combinations(minors[:40], 2):
    n1, n2 = sp.numer(sp.together(m1)), sp.numer(sp.together(m2))
    res = sp.resultant(n1.subs(Z2, 1), n2.subs(Z2, 1), Z1)
    if res != 0 and (n1.subs({Z2: 0, Z1: 1}) != 0 or n2.subs({Z2: 0, Z1: 1}) != 0):
        print("     witness pair of minors: resultant (Z2 = 1) =", sp.factor(res), "; at (1, 0):", sp.factor(n1.subs({Z2: 0, Z1: 1})), sp.factor(n2.subs({Z2: 0, Z1: 1})))
        found = True; break
print("     => rank 2 for every (Z1 : Z2), complex ratios included (P transcendental):", found)
full = sp.Matrix([col(t) for t in TK])
for sub in ({Z1: 2, Z2: 2, lam: 1}, {Z1: 1, Z2: 0, lam: 1}, {Z1: 2, Z2: 2, lam: 0}):
    print("     rank of the six polynomials at", sub, ":", full.subs(sub).rank(simplify=True))
# Counterexample to "for any choice of Phi" (Verdict item 3) when Phi is NOT so(3)-equivariant:
#   Phi' = Phi exp(c K_mu) (K_mu raises degree: exp is a finite sum on each degree).  X := Ad(exp(-c K_mu)) L_i lies in g,
#   X_Phi' = Phi L_i Phi^-1 = L_i commutes with N, and X = L_i - c [K_mu, L_i] (exact: [K, K] = 0) is not in so(3) when [K_mu, L_i] != 0.
f = sp.Function("f")(*z)
th = lambda F: sum(v*sp.diff(F, v) for v in z)
K = lambda v, F: 2*v*th(F) - rho2*sp.diff(F, v) + 4*v*F
L1 = lambda F: sum(QQ[a][1]*sp.diff(F, QQ[a][2]) - QQ[a][2]*sp.diff(F, QQ[a][1]) for a in range(2))
c1 = sp.simplify(K(X[1], L1(f)) - L1(K(X[1], f)) - K(X[2], f))
c2 = sp.simplify(K(X[1], K(X[2], f)) - K(X[2], K(X[1], f)))
print("gauge remark: [K_(q1,2), L_1] = K_(q1,3):", c1 == 0, "; [K, K] = 0:", c2 == 0,
      " => Ad(exp(-c K_(q1,2))) L_1 = L_1 - c K_(q1,3) exactly, not in so(3)")
