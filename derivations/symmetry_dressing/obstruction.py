"""What the dressing does, and the invariant that obstructs it.

 A. Image of the dressed d/dq1 on the S-wave Fock solution with harmonic content h = 1 + c2 q1.q2 + c2' (r1^2-r2^2)
    + O(4):  D psi = Phi(d_q1 h) = c2 Phi(q2) + 2 c2' Phi(q1) + O(rho^3), a P° Fock solution; the P° equation is
    checked exactly through the degree where the ring suffices, and the solvability (log) condition at rho^3
    exactly and by independent 2D quadrature.
 B. Log ladder: psi_31[1] = Phi^1(R2 1) against the closed form psi31 of src/FockExpansion.jl.
 C. [X, R2] for X in the conformal algebra of R^6 (Cartesian, exact): translations, so(6), dilation, special
    conformal.  R2 = leading part of the monodromy logarithm N; [Phi X Phi^-1, N] = 0 forces [X_lowest, R2] = 0.
Controls: lam = 0 (everything commutes: R2 = 0); a rotation (commutes).
"""
import itertools
import mpmath as mp
import sympy as sp
from sectors import *
from dressing import R2, phi1, phi2_ring, source2, PAIRS, CPL, Z1, Z2, lam, E, show

out = []
def say(s=""):
    print(s, flush=True); out.append(s)

one, zero = sp.Integer(1), sp.Integer(0)
q1v, q2v = (one, zero), (zero, one)
c2, c2p = sp.symbols("c2 c2p")

# ---------------- A. the image through rho^3 ln rho ----------------
say("A. dressed d/dq1 on psi_S = Phi(1 + c2 q1.q2 + c2' (r1^2 - r2^2) + O(4))")
h1 = (2 * c2p, c2)  # d_q1 (c2 q1.q2 + c2' (r1^2 - r2^2)) = c2 q2 + 2 c2' q1
res = {}
for name, hv in (("q2", q2v), ("q1", q1v)):
    res[name] = R2(hv, "P", 1)
def comb(F2, F1):
    return add(mul(c2, F2), mul(2 * c2p, F1))
u1 = {k: comb(res["q2"][2][k], res["q1"][2][k]) for k in PAIRS}
U1 = add(*[mul(CPL[k], u1[k]) for k in PAIRS])
say(f"  degree 1: (f, g) = {show(h1)}        [psi = q1 f + q2 g]")
say(f"  degree 2: {show(U1)}")
V = -Z1 / r1 - Z2 / r2 + lam / r12
say(f"  equation at degree 0  (Delta u1 = 2 V u0), exact: {iszero(add(lap(U1), mul(-2 * V, h1)))}")
bad = add(U1, mul(Z1, (zero, r1 / 7)))
say(f"     control, u1 perturbed by Z1 r1 q2/7 (must be False): {iszero(add(lap(bad), mul(-2 * V, h1)))}")
# degree 3: ring parts exactly; cross parts: log coefficient + solvability
U2ring = mul(-E * RHO2 / 8, h1)  # Delta(rho^2 h) = (4n+12) h = 16 h for n = 1
ok_ring = iszero(add(lap(U2ring), mul(2 * E, h1)))
keys = list(PAIRS)
logc = None
for i, a in enumerate(keys):
    for b in keys[i:]:
        src = comb(source2(res["q2"][2], a, b), source2(res["q1"][2], a, b))
        ring2 = phi2_ring({k: u1[k] for k in PAIRS}, "P", 1, a, b)
        if ring2 is not None:
            ok_ring &= iszero(add(lap(ring2), mul(-1, src)))
            U2ring = add(U2ring, mul(CPL[a] * CPL[b], ring2))
        else:
            basis = res["q2"][3]
            co = [sp.simplify(x / 10) for x in project(src, basis)]
            Y = lincomb(co, basis)
            # solvability of Delta w = src - 10 Y / rho^2  on the sphere: right side orthogonal to H_3
            rhs = add(src, mul(-10, Y))  # on rho = 1
            orth = [sp.simplify(inner(bb, rhs)) for bb in basis]
            # independent numerics (2D tanh-sinh, no Legendre expansion)
            mp.mp.dps = 20
            num = []
            for bb in basis:
                ex = sp.expand(dot(bb, rhs)).subs({c2: sp.Rational(3, 5), c2p: sp.Rational(-2, 7)})
                fn = sp.lambdify(R3, ex, "mpmath")
                def g(ph, tt, fn=fn):
                    x, y = mp.cos(ph), mp.sin(ph)
                    return fn(x, y, mp.sqrt(x * x + y * y - 2 * x * y * tt)) * (x * y) ** 2
                num.append(mp.quad(g, [0, mp.pi / 4, mp.pi / 2], [-1, 1]))
            say(f"  pair {a} {b}: not in the ring; rho^3 ln rho coefficient = {show(Y)}")
            say(f"     source - 10 Y/rho^2 orthogonal to the 4 harmonic cubics: exact {orth}, quadrature {[mp.nstr(x, 3) for x in num]}")
            num0 = []
            for bb in basis:
                ex = sp.expand(dot(bb, src)).subs({c2: sp.Rational(3, 5), c2p: sp.Rational(-2, 7)})
                fn = sp.lambdify(R3, ex, "mpmath")
                def g(ph, tt, fn=fn):
                    x, y = mp.cos(ph), mp.sin(ph)
                    return fn(x, y, mp.sqrt(x * x + y * y - 2 * x * y * tt)) * (x * y) ** 2
                num0.append(mp.quad(g, [0, mp.pi / 4, mp.pi / 2], [-1, 1]))
            say(f"     control, without the log term (must be non-zero): {[mp.nstr(x, 6) for x in num0]}")
            term = mul(CPL[a] * CPL[b], Y)
            logc = term if logc is None else add(logc, term)
say(f"  degree 3, pairs Z1^2, Z1 Z2, Z2^2, lam^2, E: closed form in the ring, equation exact: {ok_ring}")
say(f"     log-free ring part (one choice): {show(U2ring)}")
say(f"  degree 3: rho^3 ln rho coefficient of the image = {show(logc)}")
say(f"     = c2 R2(q2) + 2 c2' R2(q1): {iszero(add(logc, mul(-1, comb(res['q2'][0], res['q1'][0]))))}")
say("  (the log-free Z lam part of degree 3 is not in the ring and is not computed here; its existence is the")
say("   solvability statement above. The verification at degree 3 is therefore: exact for five coupling pairs,")
say("   and a Fredholm condition for Z1 lam, Z2 lam.)")
say()

# ---------------- B. log ladder ----------------
tot0, _, u10, _ = R2(one, "S", 0)
Zs = sp.symbols("Z")
h2 = tot0.subs({Z1: Zs, Z2: Zs, lam: 1})
u = phi1(h2, "S", 2)
psi31 = sp.expand(sum(c * u[k] for k, c in (("Z1", Zs), ("Z2", Zs), ("lam", 1))))
xi, sg, vv = r12, (r1 + r2), 2 * C12   # on rho = 1; homogenize by degree 3
src31 = Zs * (sp.pi - 2) * xi * (5 * xi**2 - 6 * RHO2) / (36 * sp.pi) + Zs**2 * (sp.pi - 2) * sg * vv / (6 * sp.pi)
say(f"B. log ladder: psi_31[h=1] = Phi^1(R2 1) equals psi31 of src/FockExpansion.jl: {sp.simplify(sp.expand(psi31 - src31)) == 0}")
say(f"   control with 5 xi^2 - 7 (must be False): {sp.simplify(sp.expand(psi31 - src31.subs(6, 7))) == 0}")
say()

# ---------------- C. commutators with R2, Cartesian ----------------
X = sp.symbols("x1:4"); Y = sp.symbols("y1:4")
A_, B_, C_ = sum(a * a for a in X), sum(b * b for b in Y), sum(a * b for a, b in zip(X, Y))
P = sp.Symbol("P")  # stands for pi (transcendental: identities in P are identities at P = pi)

def cart(f):
    """S function, polynomial in r1^2, r2^2, r12^2 -> Cartesian polynomial."""
    f = sp.expand(sp.sympify(f).subs(sp.pi, P) * P**3)
    po = sp.Poly(f, r1, r2, r12)
    o = 0
    for (a, b, c), co in po.terms():
        assert a % 2 == b % 2 == c % 2 == 0
        o += co * A_ ** (a // 2) * B_ ** (b // 2) * (A_ + B_ - 2 * C_) ** (c // 2)
    return sp.expand(o / P**3)

R2_1 = cart(tot0)
R2q = {1: tuple(cart(c) for c in res["q1"][0]), 2: tuple(cart(c) for c in res["q2"][0])}
def R2lin(h):
    """R2 on a linear form h in (x, y)."""
    o = 0
    for j in range(3):
        cx, cy = sp.diff(h, X[j]), sp.diff(h, Y[j])
        o += cx * (X[j] * R2q[1][0] + Y[j] * R2q[1][1]) + cy * (X[j] * R2q[2][0] + Y[j] * R2q[2][1])
    return sp.expand(o)

alpha = sp.simplify(sp.diff(R2_1, X[0], Y[0]))          # R2 1 = alpha q1.q2 + beta (r1^2 - r2^2)
beta = sp.simplify(sp.diff(R2_1, X[0], 2) / 2)
say(f"C. R2 1 = alpha q1.q2 + beta (r1^2 - r2^2),  alpha = {sp.factor(alpha.subs(P, sp.pi))},  beta = {sp.factor(beta.subs(P, sp.pi))}")
say(f"   alpha^2 + 4 beta^2 = {sp.factor((alpha**2 + 4*beta**2).subs(P, sp.pi))}")
say(f"   translations: [a.d1 + b.d2, R2] 1 = (2 beta a + alpha b).q1 + (alpha a - 2 beta b).q2, zero only if alpha^2 + 4 beta^2 = 0")
chk = sp.expand(sp.diff(R2_1, X[0]) - (alpha * Y[0] + 2 * beta * X[0])) == 0 and sp.expand(sp.diff(R2_1, Y[0]) - (alpha * X[0] - 2 * beta * Y[0])) == 0
say(f"     (checked: {chk})")
say(f"   dilation: [theta, R2] = 2 R2 != 0")

def W(m, i, f):
    """so(6) vector generator sum_ab m_ab (q_a x d_b)_i."""
    j, k = (i + 1) % 3, (i + 2) % 3
    Q = (X, Y)
    return sp.expand(sum(m[a][b] * (Q[a][j] * sp.diff(f, Q[b][k]) - Q[a][k] * sp.diff(f, Q[b][j])) for a in range(2) for b in range(2)))
def Tsym(i, j, f):
    """so(6) tensor generator q1_i d2_j + q1_j d2_i - q2_i d1_j - q2_j d1_i."""
    return sp.expand(X[i] * sp.diff(f, Y[j]) + X[j] * sp.diff(f, Y[i]) - Y[i] * sp.diff(f, X[j]) - Y[j] * sp.diff(f, X[i]))

rot = [[1, 0], [0, 1]]
say(f"   control, total rotation L: L(R2 1) = {W(rot, 2, R2_1)},  [L_3, R2] q1_1 = {sp.expand(W(rot, 2, R2lin(X[0])) - R2lin(W(rot, 2, X[0])))}")
say(f"   so(6) on n = 0: tensor generators T_ij (R2 1) = {sp.factor(Tsym(0, 1, R2_1))} (ij = 12), {sp.factor(Tsym(0, 0, R2_1))} (ij = 11)")
ma, mb, mc = sp.symbols("m11 m12 m22")
gen = W([[ma, mb], [mb, mc]], 2, R2_1)
say(f"      vector generators W^(m)_3 (R2 1) = {sp.factor(gen)}   => stabilizer: m in span(1, M), M = [[beta, alpha/2], [alpha/2, -beta]]")
M = [[beta, alpha / 2], [alpha / 2, -beta]]
say(f"      (W^(M)(R2 1) = {W(M, 2, R2_1)})")
comm = {}
for i, j in itertools.product(range(3), range(3)):
    for nm, h in (("q1", X[j]), ("q2", Y[j])):
        comm[(i, j, nm)] = sp.expand(W(M, i, R2lin(h)) - R2lin(W(M, i, h)))
nz = {k: v for k, v in comm.items() if v != 0}
say(f"   so(6) on n = 1: [W^(M)_i, R2] q_j non-zero for {len(nz)} of {len(comm)} (i, j, q1|q2)")
ex = sp.factor(comm[(0, 0, "q1")].subs(P, sp.pi))
say(f"      e.g. [W^(M)_1, R2] q1_1 = {ex}")
sub0 = {lam: 0}
say(f"      control lam = 0: {sp.expand(comm[(0,0,'q1')].subs(sub0))};  Z1 = Z2 = Z, lam = 1: {sp.factor(comm[(0,0,'q1')].subs({Z1: Zs, Z2: Zs, lam: 1}).subs(P, sp.pi))}")
# special conformal K_mu h = (2n+4) x_mu h - rho^2 d_mu h  (d = 6)
rho2 = A_ + B_
TK = []
for Q, lbl in ((X, "q1"), (Y, "q2")):
    for j in range(3):
        TK.append(sp.expand(8 * Q[j] * R2_1 - rho2 * sp.diff(R2_1, Q[j]) - 4 * R2lin(Q[j])))
monos = sorted({m for tpoly in TK for m in sp.Poly(tpoly, *X, *Y).monoms()})
Mat = sp.Matrix([[sp.Poly(tpoly, *X, *Y).coeff_monomial(m) for m in monos] for tpoly in TK])
for sub, lbl in (({Z1: 2, Z2: 2, lam: 1}, "Z1=Z2=2, lam=1"), ({Z1: 2, Z2: sp.Rational(3, 7), lam: sp.Rational(5, 3)}, "Z1=2, Z2=3/7, lam=5/3"),
                 ({Z1: 2, Z2: 0, lam: 1}, "Z1=2, Z2=0, lam=1"), ({Z1: 2, Z2: 2, lam: 0}, "lam=0 (control: rank 0)")):
    Ms = Mat.subs(sub)
    rk = Ms.rank(simplify=True)
    say(f"   special conformal: rank of the six polynomials [K_mu, R2] 1 over Q(pi), {lbl}: {rk}")
say(f"      [K_(q1,1), R2] 1 at Z1 = Z2 = Z, lam = 1: {sp.factor(TK[0].subs({Z1: Zs, Z2: Zs, lam: 1}).subs(P, sp.pi))}")
open("out_obstruction.txt", "w").write("\n".join(out) + "\n")
