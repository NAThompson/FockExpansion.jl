"""Independent checks of README.md, sections 1-4 (symmetry operators of the two-electron operator on R^6).

Every formula and every "(checks.py)" claim of sections 2-4 is re-derived here from scratch and tested
by exact symbolic computation or exact linear algebra over Q or Q(i).  One PASS/FAIL line per check.
Conventions (derived here, not copied): symbol of a(q) d^alpha is a(q) (ip)^alpha,
A o B = sum_g ((-i)^|g| / g!) d_p^g A d_q^g B,  {A,B} = d_pA.d_qB - d_qA.d_pB,  D = p.d_q,
zeta_a = (e_a x q1).d_q1 + (e_a x q2).d_q2,  zeta_a Y = J_a Y (J_a acts on the component index mu),
so that [J_x, J_y] = J_z and J_a = [e_a]x for j = 1.

usage:  python checks.py [section numbers ...]  > out_checks.txt
"""
import itertools
import random
import sys
import time

import sympy as sp
from flint import fmpq, fmpq_mat
from sympy.polys.groebnertools import groebner as gb_low
from sympy.polys.orderings import grevlex
from sympy.polys.rings import ring

random.seed(20261206)
I = sp.I
QQ = sp.QQ
RES = []


def rep(tag, ok, msg):
    RES.append((tag, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {msg}", flush=True)


def info(msg):
    print(f"       {msg}", flush=True)


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def unit(a):
    return [1 if k == a else 0 for k in range(3)]


def rq(lo=-7, hi=7):
    while True:
        n = random.randint(lo, hi)
        if n:
            return sp.Rational(n, random.randint(1, 4))


def rg():
    return rq() + I * rq()


def tofmpq(x):
    try:
        return fmpq(int(x.numerator), int(x.denominator))
    except AttributeError:
        x = sp.Rational(x)
        return fmpq(int(x.p), int(x.q))


def qrank(rows):
    rows = [list(r) for r in rows]
    if not rows or not rows[0]:
        return 0
    return fmpq_mat(len(rows), len(rows[0]), [tofmpq(x) for r in rows for x in r]).rank()


def crank(rows):
    """rank over Q(i) of a matrix of Gaussian rationals: rank_R [[A,-B],[B,A]] = 2 rank_C (A+iB)."""
    A = [[sp.re(sp.nsimplify(x)) for x in r] for r in rows]
    B = [[sp.im(sp.nsimplify(x)) for x in r] for r in rows]
    big = [a + [-y for y in b] for a, b in zip(A, B)] + [b + a for a, b in zip(A, B)]
    r2 = qrank(big)
    assert r2 % 2 == 0
    return r2 // 2


def dict_rank(rowdicts, ncols=None):
    """rank of a sparse matrix given as list of {key: value} (keys = column labels)."""
    keys = {}
    for d in rowdicts:
        for k in d:
            keys.setdefault(k, len(keys))
    if not keys or not rowdicts:
        return 0
    M = fmpq_mat(len(rowdicts), len(keys))
    for i, d in enumerate(rowdicts):
        for k, v in d.items():
            M[i, keys[k]] = tofmpq(v)
    return M.rank()


def shell_point(n, twoE):
    """Gaussian-rational x in Q(i)^n with sum x_k^2 = twoE (exact)."""
    while True:
        x = [rg() for _ in range(n - 2)]
        c = sp.expand(twoE - sum(v * v for v in x))
        s = rg()
        a = sp.expand((s + c / s) / 2)
        b = sp.expand((s - c / s) / (2 * I))
        x += [sp.nsimplify(sp.simplify(a)), sp.nsimplify(sp.simplify(b))]
        if sp.simplify(sum(v * v for v in x) - twoE) == 0:
            return x


def multiindices(n, deg):
    for g in itertools.product(range(deg + 1), repeat=n):
        if sum(g) <= deg:
            yield g


def compose(A, B, Q, P, eps=1):
    """symbol of the composition: sum_g ((-i eps)^|g|/g!) d_p^g A d_q^g B   (A polynomial in p)."""
    A = sp.expand(A)
    deg = sp.Poly(A, *P).total_degree()
    res = 0
    for g in multiindices(len(Q), deg):
        dA, dB, fact = A, B, 1
        for k, e in enumerate(g):
            if e:
                dA = sp.diff(dA, P[k], e)
                dB = sp.diff(dB, Q[k], e)
                fact *= sp.factorial(e)
        if dA == 0 or dB == 0:
            continue
        res += (-I * eps) ** sum(g) / fact * dA * dB
    return sp.expand(res)


def apply_symbol(sym, u, Q, P):
    """the operator with symbol sym (a (ip)^alpha <-> a d^alpha, i.e. p^alpha <-> (-i)^|alpha| d^alpha) applied to u."""
    res = 0
    for mon, c in sp.Poly(sp.expand(sym), *P).terms():
        d = u
        for k, e in enumerate(mon):
            if e:
                d = sp.diff(d, Q[k], e)
        res += c * (-I) ** sum(mon) * d
    return res


def zero_sqrt(expr, S, extra=None):
    """exact zero test for an expression containing half-integer powers of the polynomial S."""
    R = sp.Symbol("R_aux", positive=True)
    e = expr.replace(lambda x: x.is_Pow and x.base == S, lambda x: R ** (2 * x.exp))
    num = sp.numer(sp.together(e))
    if extra is not None:
        num = extra(num)
    return sp.expand(sp.rem(sp.expand(num), R**2 - S, R)) == 0


# ======================================================================================== section 1
def sec1():
    print("\n== 1. composition formula and graded equations (README sections 1-2, Step A)")
    # (a) composition formula against actual differential operators, n = 2, orders <= 2, generic coefficients
    x, y, px, py = sp.symbols("x y p_x p_y")
    Q, P = [x, y], [px, py]

    def gen(name, order, Q=Q, P=P):
        s = 0
        for mon in multiindices(len(Q), order):
            s += sp.Function(name + "".join(map(str, mon)))(*Q) * sp.prod([(I * P[k]) ** e for k, e in enumerate(mon)])
        return s

    A, B = gen("a", 2), gen("b", 2)
    u = sp.Function("u")(x, y)
    d = sp.expand(apply_symbol(A, apply_symbol(B, u, Q, P), Q, P) - apply_symbol(compose(A, B, Q, P), u, Q, P))
    rep("1a", d == 0, "A∘B = Σ_γ ((−i)^|γ|/γ!) ∂_p^γA ∂_q^γB reproduces the composition of actual operators "
        "(n = 2, orders ≤ 2, generic function coefficients, applied to a generic u)")

    # (b) graded equations, generic symbols in n = 3: eps counts the degree (V and every d/dq lower it by one)
    Q = list(sp.symbols("x1:4"))
    P = list(sp.symbols("p1:4"))
    eps, E = sp.symbols("eps E")
    T = sum(v**2 for v in P) / 2
    V = sp.Function("V")(*Q)
    s0, s1, s2 = (gen(nm, 2, Q, P) for nm in ("s", "t", "w"))
    r1, r2 = gen("r", 2, Q, P), gen("z", 2, Q, P)
    h = T - E + eps * V
    X = sp.expand(compose(h, s0 + eps * s1 + eps**2 * s2, Q, P, eps) - compose(s0 + eps * r1 + eps**2 * r2, h, Q, P, eps))
    D = lambda F: sum(P[k] * sp.diff(F, Q[k]) for k in range(3))
    PB = lambda F, G: sum(sp.diff(F, P[k]) * sp.diff(G, Q[k]) - sp.diff(F, Q[k]) * sp.diff(G, P[k]) for k in range(3))
    lap = lambda F: sum(sp.diff(F, v, 2) for v in Q)
    m = I * (r1 - s1)
    c0 = sp.expand(X.coeff(eps, 0))
    c1 = sp.expand(X.coeff(eps, 1) + I * (D(s0) - m * (T - E)))
    c2 = sp.expand(X.coeff(eps, 2) - ((T - E) * (s2 - r2) - I * (D(s1) - PB(s0, V) - m * V - I / 2 * lap(s0))))
    rep("1b", c0 == 0 and c1 == 0 and c2 == 0,
        "graded parts of HS − RH with ρ⁰ = s⁰ (generic symbols of p-degree ≤ 2, n = 3): degree d: 0;  "
        "d−1: −i[Ds⁰ − m(T−E)], m = i(ρ¹−s¹);  d−2: (T−E)(s²−ρ²) − i[Ds¹ − {s⁰,V} − mV − (i/2)Δ_q s⁰]  "
        "(sign of {,}: ∂_p s⁰·∂_q V; the quantum term is +(i/2)Δ_q s⁰)")

    # (c) the real thing in 6D: L_k commutes with H at symbol level
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    p = list(sp.symbols("u1 v1 w1 u2 v2 w2"))
    Z1, Z2, lam = sp.symbols("Z1 Z2 lam")
    q1, q2, p1, p2 = q[:3], q[3:], p[:3], p[3:]
    q12 = [a - b for a, b in zip(q1, q2)]
    V6 = -Z1 / sp.sqrt(dot(q1, q1)) - Z2 / sp.sqrt(dot(q2, q2)) + lam / sp.sqrt(dot(q12, q12))
    h6 = sum(v**2 for v in p) / 2 + V6
    L = [a + b for a, b in zip(cross(q1, p1), cross(q2, p2))]
    ok = all(sp.simplify(compose(h6, Lk, q, p) - compose(Lk, h6, q, p)) == 0 for Lk in L)
    rep("1c", ok, "sym(H∘L̂_k) = sym(L̂_k∘H) in 6D with the full V (s⁰ = L_k, d = 1, s¹ = 0: the d−2 equation is {L_k, V} = 0)")


# ======================================================================================== section 2
def sec2():
    print("\n== 2. genericity of the roots on a free orbit q + t p in C^6")
    t = sp.Symbol("t")
    for label, twoE in (("2E = −29/5 (E = −2.9)", sp.Rational(-29, 5)), ("E = 0", 0)):
        ok, det = True, []
        for trial in range(3):
            p = shell_point(6, twoE)
            q = [rg() for _ in range(6)]
            x = [sp.expand(q[k] + t * p[k]) for k in range(6)]
            x1, x2 = x[:3], x[3:]
            x12 = [a - b for a, b in zip(x1, x2)]
            cr = cross(x1, x2)
            pol = {"r1²": dot(x1, x1), "r2²": dot(x2, x2), "r12²": dot(x12, x12), "ρ²": dot(x, x), "|q1×q2|²": dot(cr, cr)}
            pol = {k: sp.Poly(sp.expand(v), t, domain=sp.QQ_I) for k, v in pol.items()}
            degs = [pol[k].degree() for k in pol]
            want = [2, 2, 2, 1 if twoE == 0 else 2, 4]
            ok &= degs == want
            for k, f in pol.items():
                if f.degree() > 1:
                    ok &= f.discriminant() != 0
            for a, b in itertools.combinations(pol, 2):
                ok &= pol[a].resultant(pol[b]) != 0
            det.append(degs)
        rep("2 " + label, ok, f"r1², r2², r12², ρ², |q1×q2|² on 3 random Gaussian-rational shell orbits: degrees {det[0]}, "
            "all discriminants ≠ 0 (simple roots), all 10 pairwise resultants ≠ 0 (distinct roots)")
    info("(discriminants/resultants are polynomial in (q,p) and M_E is irreducible, so one example proves genericity;")
    info(" consequence used in Step A: every nontrivial character, including the w3 one, dies in s⁰ on R^6.)")
    # irreducibility facts used in B2 (generic point of the divisors)
    q = sp.symbols("x1 y1 z1 x2 y2 z2")
    p = sp.symbols("u1 v1 w1 u2 v2 w2")
    l1 = cross(q[:3], p[:3])
    qq = [a - b for a, b in zip(q[:3], q[3:])]
    vv = [a - b for a, b in zip(p[:3], p[3:])]
    f1 = sp.factor_list(sp.expand(dot(l1, l1)), extension=I)[1]
    # |q×v|² is ℓ1·ℓ1 after the invertible linear substitution q1 → q1 − q2, p1 → p1 − p2
    sub = {q[k]: qq[k] for k in range(3)}
    sub.update({p[k]: vv[k] for k in range(3)})
    same = sp.expand(dot(l1, l1).subs(sub, simultaneous=True) - dot(cross(qq, vv), cross(qq, vv))) == 0
    rep("2 irreducible", len(f1) == 1 and f1[0][1] == 1 and same,
        "ℓ1·ℓ1 and |q×v|² are irreducible over Q(i) as polynomials in (q,p) (for fixed p they split only after adjoining "
        "√a resp. √|v|²): the B2 divisors are irreducible and are not of the form G(q) = 0 or B(p,L) = 0")


# ======================================================================================== section 3
def sec3():
    print("\n== 3. B1: the formal chain behind the residue argument")
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    p = list(sp.symbols("u1 v1 w1 u2 v2 w2"))
    E, g = sp.symbols("E g")
    T = sum(v**2 for v in p) / 2
    D = lambda F: sum(p[k] * sp.diff(F, q[k]) for k in range(6))
    PB = lambda F, G: sum(sp.diff(F, p[k]) * sp.diff(G, q[k]) - sp.diff(F, q[k]) * sp.diff(G, p[k]) for k in range(6))
    inv = [q[i] * p[j] - q[j] * p[i] for i in range(6) for j in range(i + 1, 6)]
    gens = p + inv
    f = sum(random.randint(-3, 3) * random.choice(gens) * random.choice(gens) for _ in range(7)) + random.choice(inv) + p[0] * inv[3] * inv[9]
    mons = [random.choice(q) * random.choice(p), random.choice(q) ** 2 * random.choice(p), random.choice(q) * random.choice(q),
            random.choice(p) * random.choice(p) * random.choice(q)]
    kap = sum(random.randint(1, 4) * mm for mm in mons)
    m = D(kap)
    L = [x + y for x, y in zip(cross(q[:3], p[:3]), cross(q[3:], p[3:]))]
    gk = [q[0] * p[4] + q[5] ** 2, p[1] * p[3] * q[2] - q[4], q[1] * q[3] + p[2] * q[0]]      # not rotation invariant
    al, be, ga = sp.symbols("alpha beta gamma")
    shear = [2 * al * p[0] + ga * p[3], 2 * al * p[1] + ga * p[4], 2 * al * p[2] + ga * p[5],
             2 * be * p[3] + ga * p[0], 2 * be * p[4] + ga * p[1], 2 * be * p[5] + ga * p[2]]     # all q with L(q, p) = 0
    toC = dict(zip(q, shear))
    assert all(sp.expand(Lk.subs(toC, simultaneous=True)) == 0 for Lk in L)
    results = {}
    for mode in ("R^6", "C"):
        if mode == "R^6":
            s0 = f + kap * (T - E)
            onshell = lambda X: sp.expand(sp.numer(sp.together(X)).subs(E, T)) == 0
        else:
            s0 = f + kap * (T - E) + sum(Lk * g_ for Lk, g_ in zip(L, gk))
            onshell = lambda X: sp.expand(sp.numer(sp.together(X)).subs(E, T).subs(toC, simultaneous=True)) == 0
        ok0 = onshell(D(s0) - m * (T - E))
        Y = lambda G: PB(s0, G)
        out = []
        for name in ("nucleus 1", "pair"):
            if name == "nucleus 1":
                qq, vv = q[:3], p[:3]
                gradV = lambda R: [-g * c / R**3 for c in qq] + [0, 0, 0]          # V = g/R, R = |q1|
            else:
                qq = [a - b for a, b in zip(q[:3], q[3:])]
                vv = [a - b for a, b in zip(p[:3], p[3:])]
                gradV = lambda R: [-g * c / R**3 for c in qq] + [g * c / R**3 for c in qq]   # V = g/|q1-q2|
            a, B, Qd = dot(vv, vv), dot(qq, vv), dot(qq, qq)
            okp = sp.expand(D(a)) == 0 and sp.expand(D(B) - a) == 0 and sp.expand(D(Qd) - 2 * B) == 0
            okc = all(onshell(D(Y(G)) - Y(D(G)) - m * D(G)) for G in (a, B, Qd))
            tau = (Y(B) - (B / a) * Y(a)) / a
            okt = onshell(D(tau) - m)
            Pp = Y(Qd) - tau * D(Qd)
            okP = onshell(D(D(Pp)) - 2 * Y(a)) and onshell(D(D(D(Pp))))
            R = sp.Symbol("R")
            Vg = g / R
            YV = sum(sp.diff(s0, p[k]) * gradV(R)[k] for k in range(6))
            DV = -g * B / R**3
            expr = YV + m * Vg - (D(tau) * Vg + tau * DV) + (g / 2) * Pp / R**3
            expr = sp.expand(sp.numer(sp.together(expr))).subs(R, sp.sqrt(Qd))
            okD = onshell(expr)
            out.append((name, okp, okc, okt, okP, okD))
        results[mode] = (ok0 and all(all(o[1:]) for o in out), out)
    rep("3a", results["R^6"][0], "with s⁰ = f(free invariants) + κ(q,p)(T−E) random, m = Dκ, Y = X_{s⁰}; for nucleus 1 (a,B₁,Q₁) and the pair "
        "(|v|², q·v, r12²):  Ds⁰ = m(T−E);  D(YG) ≡ Y(DG) + m·DG for G = a,B,Q;  Dτ ≡ m;  D²P ≡ 2Ya;  D³P ≡ 0;  "
        "(YV + mV) − D(τV) ≡ −(g/2)P/Q^{3/2} for V = g/√Q  (g = −Z₁: +(Z₁/2)P/Q₁^{3/2};  g = λ: −(λ/2)P/r12³); all mod (T−E)  "
        + str(results["R^6"][1]))
    rep("3a on C", results["C"][0], "the same chain on the constraint surface with a NON-invariant extension s⁰ = f + κ(T−E) + Σ_k L_k g_k "
        "(g_k arbitrary): all identities hold modulo (T−E, L) (exact, on the parametrised fibre q = α(2p1,0) + β(0,2p2) + γ(p2,p1)): "
        "section 3's 'B1 with any extension of λ⁰ off C' is justified  " + str(results["C"][1]))
    # residue at infinity of P/Q^{3/2} dt, Q = Q0 + 2 B t + al^2 t^2 (a = al^2), P = P0 + P1 t + P2 t^2
    s, al, P0, P1, P2, Q0, Bq = sp.symbols("s alpha P0 P1 P2 Q0 B")
    gs = -(P0 + P1 / s + P2 / s**2) * s**3 / al**3 * (1 + 2 * Bq * s / al**2 + Q0 * s**2 / al**2) ** sp.Rational(-3, 2) / s**2
    ser = sp.series(gs, s, 0, 2).removeO()
    res = sp.simplify(ser.coeff(s, -1))
    rep("3b", sp.simplify(res + P2 / al**3) == 0 and sp.simplify(ser.coeff(s, -2)) == 0 and sp.simplify(ser.coeff(s, -3)) == 0,
        "P/Q^{3/2} dt at t = ∞ on z² = Q (z ~ ±√a t): simple pole with residue ∓P₂/a^{3/2}, P₂ = ½D²P = Ya; "
        "so the residues of (Z₁/2)P/Q₁^{3/2} dt are ±(Z₁/2)Ya/a^{3/2} as stated")


# ======================================================================================== section 4
def sec4():
    print("\n== 4. shears and their invariants")
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    p = list(sp.symbols("u1 v1 w1 u2 v2 w2"))
    q1, q2, p1, p2 = q[:3], q[3:], p[:3], p[3:]
    a, b, c = dot(p1, p1), dot(p2, p2), dot(p1, p2)
    pi = cross(p1, p2)
    L = [x + y for x, y in zip(cross(q1, p1), cross(q2, p2))]
    Xq = lambda F: [sp.diff(F, v) for v in p]            # q-part of the Hamiltonian field X_F = {F, .}
    Xp = lambda F: [-sp.diff(F, v) for v in q]
    sh = [Xq(a), Xq(b), Xq(c)]
    ok = sh == [[2 * v for v in p1] + [0, 0, 0], [0, 0, 0] + [2 * v for v in p2], p2 + p1] and all(Xp(F) == [0] * 6 for F in (a, b, c))
    rep("4a", ok, "X_a, X_b, X_c are the constant shears ∂_q along (2p1,0), (0,2p2), (p2,p1) (and do not move p)")
    M = sp.Matrix(sh)
    minors = [sp.expand(M[:, list(cols)].det()) for cols in itertools.combinations(range(6), 3)]
    G = sp.groebner(pi, *p, order="grevlex")
    ok1 = all(G.reduce(mn)[1] == 0 for mn in minors)
    yv = sp.Symbol("yv")
    ok2 = all(sp.groebner(minors + [1 - yv * pk], *p, yv, order="grevlex").exprs == [1] for pk in pi)
    rep("4b", ok1 and ok2, "the three shears have rank 3 exactly when π ≠ 0 (all 3×3 minors lie in the ideal (π), and "
        "minors = 0 ⇒ π = 0 by Rabinowitsch/Gröbner)")
    shear = lambda F, s: sum(s[k] * sp.diff(F, q[k]) for k in range(6))
    okL = all(sp.expand(shear(Lk, s)) == 0 for Lk in L for s in sh)
    okid = sp.expand(dot(L, p1) + dot(q2, pi)) == 0 and sp.expand(dot(L, p2) - dot(q1, pi)) == 0
    rep("4c", okL and okid, "L (hence L·p1 = −q2·π, L·p2 = q1·π, L·π) and p are invariant under the three shears")
    J = sp.Matrix([[sp.diff(F, v) for v in q + p] for F in p + L])
    pt = {v: rq() for v in q + p}
    r9 = qrank(J.subs(pt).tolist())
    JL = sp.Matrix([[sp.diff(F, v) for v in q] for F in L])
    r3 = qrank(JL.subs(pt).tolist())
    okk = all(sp.expand(e) == 0 for e in (JL * sp.Matrix(sh).T))
    minorsL = [sp.expand(JL[:, list(cols)].det()) for cols in itertools.combinations(range(6), 3)]
    okm = all(G.reduce(mn)[1] == 0 for mn in minorsL) and all(
        sp.groebner(minorsL + [1 - yv * pk], *p, yv, order="grevlex").exprs == [1] for pk in pi)
    rep("4d", r9 == 9 and r3 == 3 and okk and okm,
        "(p, L) are 9 independent functions (Jacobian rank 9); for π ≠ 0 the linear map q ↦ L(q,p) has rank 3 and its "
        "kernel is exactly the span of the shears: every fibre of (q,p) ↦ (p,L) is one shear orbit, so shear-invariant "
        "functions = functions of (p, L)")


# ======================================================================================== section 5
def sec5():
    print("\n== 5. transport solutions and the bracket {f, V}")
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    p = list(sp.symbols("u1 v1 w1 u2 v2 w2"))
    uu = list(sp.symbols("a1 a2 a3"))
    Z1, lam = sp.symbols("Z1 lam")
    q1, q2, p1, p2 = q[:3], q[3:], p[:3], p[3:]
    D = lambda F: sum(p[k] * sp.diff(F, q[k]) for k in range(6))
    S1 = sp.expand(dot(q1, q1))
    r1 = sp.sqrt(S1)
    l1 = cross(q1, p1)
    sol1 = -Z1 * dot(cross(q1, uu), l1) / (dot(l1, l1) * r1)
    ok1 = zero_sqrt(D(sol1) - Z1 * dot(q1, uu) / r1**3, S1)
    # pair: the expression depends on (q1,q2,p1,p2) only through q = q1 − q2, v = p1 − p2, and D g(q, v) = v·∂_q g
    # (checked on a generic g); so the pair identity is a 3D identity in (q, v, ω)
    qq = [x - y for x, y in zip(q1, q2)]
    vv = [x - y for x, y in zip(p1, p2)]
    Qs, Vs = list(sp.symbols("Q1 Q2 Q3")), list(sp.symbols("V1 V2 V3"))
    gf = sp.Function("g")(*Qs, *Vs)
    rel = dict(zip(Qs + Vs, qq + vv))
    chain = sp.expand(D(gf.subs(rel)).doit() - sum(Vs[k] * sp.diff(gf, Qs[k]) for k in range(3)).subs(rel).doit())
    Drel = lambda F: sum(Vs[k] * sp.diff(F, Qs[k]) for k in range(3))
    S12 = sp.expand(dot(Qs, Qs))
    r12 = sp.sqrt(S12)
    qv = cross(Qs, Vs)
    sol12 = lam * dot(cross(Qs, uu), qv) / (dot(qv, qv) * r12)
    ok2 = chain == 0 and zero_sqrt(Drel(sol12) + lam * dot(Qs, uu) / r12**3, S12)
    rep("5a", ok1 and ok2, "for constant u, ω (3D vectors):  D[−Z₁ (q1×u)·ℓ1/(|ℓ1|² r1)] = Z₁ (q1·u)/r1³  and  "
        "D[λ (q×ω)·(q×v)/(|q×v|² r12)] = −λ (q·ω)/r12³  identically")
    # {f, V} for f = f(p, L)
    Ls = list(sp.symbols("L1 L2 L3"))
    L = [x + y for x, y in zip(cross(q1, p1), cross(q2, p2))]
    R = sp.Symbol("R")
    s12 = sp.sqrt(sp.expand(dot(qq, qq)))
    gV1 = [sp.diff(-Z1 / r1, v) for v in q]                 # = Z1 q1/r1³
    gV12 = [sp.diff(lam / s12, v) for v in q]              # = −λ q/r12³ on q1, +λ q/r12³ on q2
    okg = all(sp.simplify(gV1[k] - Z1 * q1[k] / r1**3) == 0 for k in range(3)) and gV1[3:] == [0, 0, 0]
    okg &= all(sp.simplify(gV12[k] + lam * qq[k] / s12**3) == 0 and sp.simplify(gV12[3 + k] - lam * qq[k] / s12**3) == 0 for k in range(3))
    fs = [p[0] * Ls[2] + p[4] ** 2 * Ls[0], dot(p1, p2) * Ls[1] * Ls[2] + p[2] ** 3 + p[3] * p[0] * Ls[0] ** 2,
          Ls[0] * Ls[1] * p[0] * p[5] - 3 * p[1] * p[4] * Ls[2], p[0] * p[1] * p[3] + Ls[0] * Ls[2]]
    ok = okg
    for f in fs:
        sub = dict(zip(Ls, L))
        F = f.subs(sub)
        u = [sp.diff(f, v).subs(sub) for v in p1]
        w = [(sp.diff(f, v1) - sp.diff(f, v2)).subs(sub) for v1, v2 in zip(p1, p2)]
        ok &= sp.expand(D(F)) == 0
        # {F, V} = ∂_pF·∂_qV (V independent of p); compare the polynomial factors of 1/r³
        ok &= sp.expand(sum(sp.diff(F, p1[k]) * q1[k] for k in range(3)) - dot(q1, u)) == 0
        ok &= sp.expand(sum((sp.diff(F, p1[k]) - sp.diff(F, p2[k])) * qq[k] for k in range(3)) - dot(qq, w)) == 0
    rep("5b", ok, "for f = f(p, L(q,p)) (4 polynomial f):  Df = 0,  {f, V₁} = ∂_pf·∂_qV₁ = Z₁ (q1·u)/r1³ with u = ∂f/∂p1 at fixed L,  "
        "{f, V₁₂} = −λ (q·ω)/r12³ with ω = (∂_{p1} − ∂_{p2})f at fixed L  (V₁ = −Z₁/r1, V₁₂ = λ/r12, {A,B} = ∂_pA·∂_qB − ∂_qA·∂_pB): "
        "the L-derivative drops out and the signs of both formulas of section 2 are consistent with 5a")


# ======================================================================================== section 6
def sec6():
    print("\n== 6. Runge–Lenz control (hydrogen for electron 1)")
    X = list(sp.symbols("x y z"))
    P = list(sp.symbols("p_x p_y p_z"))
    Z = sp.Symbol("Z")
    S = sp.expand(dot(X, X))
    r = sp.sqrt(S)
    u = sp.Function("u")(*X)
    pop = lambda k, f: -I * sp.diff(f, X[k])
    eps3 = sp.LeviCivita

    def Lop(b, f):
        return sum(eps3(b, c, d) * X[c] * pop(d, f) for c in range(3) for d in range(3))

    def Aop(k, f):
        s = 0
        for a in range(3):
            for b in range(3):
                e = eps3(k, a, b)
                if e:
                    s += sp.Rational(1, 2) * e * (pop(a, Lop(b, f)) - Lop(a, pop(b, f)))
        return s - Z * X[k] / r * f

    Hop = lambda f: -sum(sp.diff(f, v, 2) for v in X) / 2 - Z / r * f
    okop = all(zero_sqrt(sp.expand(Hop(Aop(k, u)) - Aop(k, Hop(u))), S) for k in range(3))
    rep("6a", okop, "Â_k = ½(p̂×L̂ − L̂×p̂)_k − Z q_k/r commutes with −½Δ − Z/r (applied to a generic u(x,y,z))")
    ell = cross(X, P)
    okall = True
    for k in range(3):
        symA = 0
        for a in range(3):
            for b in range(3):
                e = eps3(k, a, b)
                if e:
                    symA += sp.Rational(1, 2) * e * (compose(P[a], ell[b], X, P) - compose(ell[a], P[b], X, P))
        s_top = sp.expand(cross(P, ell)[k])
        s_low = sp.expand(symA - s_top) - Z * X[k] / r
        symA = symA - Z * X[k] / r
        okall &= sp.expand(apply_symbol(symA, u, X, P) - Aop(k, u)) == 0           # dictionary
        okall &= sp.expand(symA + Z * X[k] / r - s_top - I * P[k]) == 0             # s0 = (p×l)_k (degree 1), s1 = +i p_k − Z q_k/r (degree 0)
        h = sum(v**2 for v in P) / 2 - Z / r
        okall &= zero_sqrt(compose(h, symA, X, P) - compose(symA, h, X, P), S)      # full symbol identity
        # formula of section 2 with u = d f/dp at fixed l, f = (p × l)_k
        lsym = list(sp.symbols("l1 l2 l3"))
        f = cross(P, lsym)[k]
        uvec = [sp.diff(f, v).subs(dict(zip(lsym, ell))) for v in P]
        s1 = -Z * dot(cross(X, uvec), ell) / (dot(ell, ell) * r)
        okall &= zero_sqrt(s1 + Z * X[k] / r, S)
        # and the graded equations: D s0 = 0 (m = 0), D s1 = {s0, V} + (i/2) Δ_q s0
        D = lambda F: sum(P[j] * sp.diff(F, X[j]) for j in range(3))
        PBV = sum(sp.diff(s_top, P[j]) * sp.diff(-Z / r, X[j]) for j in range(3))
        okall &= sp.expand(D(s_top)) == 0 and zero_sqrt(D(s_low) - PBV - I / 2 * sum(sp.diff(s_top, v, 2) for v in X), S)
    rep("6b", okall, "symbol dictionary on Â_k: operator = Op(symbol); s⁰ = (p×ℓ)_k (degree 1), s¹ = +i p_k − Z q_k/r (degree 0), "
        "sym(H∘Â) = sym(Â∘H); Ds⁰ = 0 and Ds¹ = {s⁰,V} + (i/2)Δ_q s⁰; and the section-2 formula with u = ∂f/∂p at fixed ℓ, "
        "f = (p×ℓ)_k, gives exactly s¹₁ = −Z q_k/r (no ambiguity: the r-odd solution is unique)")


# ======================================================================================== section 7
def lie_closure(gens):
    basis, rows = [], []
    queue = list(gens)
    while queue:
        Mx = queue.pop()
        v = list(Mx)
        if any(v) and qrank(rows + [v]) > len(rows):
            rows.append(v)
            for Bm in basis:
                queue.append(Mx * Bm - Bm * Mx)
            basis.append(Mx)
    return basis


def helium_b2_count(twoE, pdeg, totdeg, use_pair=True):
    """f(p, L), normal forms modulo p1²+p2² − 2E (p2z² eliminated): kernel of the two rotation conditions."""
    R, *g = ring("p1x p1y p1z p2x p2y p2z Lx Ly Lz", QQ)
    p1, p2 = g[0:3], g[3:6]
    Srep = twoE - sum(v**2 for v in g[0:5])

    def nf(pol):
        res = R.zero
        for mon, cf in pol.terms():
            k, r = divmod(mon[5], 2)
            if k == 0:
                res += R({mon: cf})
            else:
                m2 = list(mon)
                m2[5] = r
                res += R({tuple(m2): cf}) * Srep**k
        return res

    basis = [m for m in multiindices(9, totdeg) if sum(m[:6]) <= pdeg and m[5] <= 1]
    cols = {}
    for j, mon in enumerate(basis):
        f = R({mon: QQ(1)})
        d1 = [f.diff(v) for v in p1]
        d2 = [f.diff(v) for v in p2]
        conds = cross(p1, d1)
        if use_pair:
            conds += cross([x - y for x, y in zip(p1, p2)], [x - y for x, y in zip(d1, d2)])
        for ci, cnd in enumerate(conds):
            for m2, cf in nf(cnd).terms():
                cols.setdefault((ci, m2), {})[j] = cf
    rank = dict_rank(list(cols.values()))
    nL = sum(1 for m in basis if sum(m[:6]) == 0)
    return len(basis), rank, nL


def control_count(names, twoE_gen, I0f, condfs, knownf, n, extraf=None):
    """f in Q[names], degree <= n.  conditions: cond(f) in J (radical) for each (cond, Jextra).  Returns
    (dim of solutions modulo I0, dim of the span of the known symbols modulo I0, all known pass?)."""
    R, *g = ring(names, QQ, order=grevlex)
    I0 = I0f(g)
    G0 = gb_low(I0, R)
    mons = [m for m in multiindices(len(g), n)]
    rows_by_col = []
    Gs = [(cf, gb_low(I0 + Jex(g), R)) for cf, Jex in condfs]
    for mon in mons:
        f = R({mon: QQ(1)})
        d = {}
        for ci, (cf, G) in enumerate(Gs):
            for m2, c in cf(f, g).rem(G).terms():
                d[(ci, m2)] = c
        rows_by_col.append(d)
    rank = dict_rank(rows_by_col)
    ktot = len(mons) - rank
    nstd = dict_rank([dict(R({m: QQ(1)}).rem(G0).terms()) for m in mons])
    kmod = ktot - (len(mons) - nstd)
    kn = knownf(g, n, R)
    okknown = all(cf(f, g).rem(G) == 0 for f in kn for cf, G in Gs)
    dk = dict_rank([dict(f.rem(G0).terms()) for f in kn])
    dk2 = None
    if extraf is not None:
        ex = extraf(g, n, R)
        okknown &= all(cf(f, g).rem(G) == 0 for f in ex for cf, G in Gs)
        dk2 = dict_rank([dict(f.rem(G0).terms()) for f in kn + ex])
    return kmod, dk, okknown, len(mons), dk2


def weighted_products(gens_w, n, R):
    """all products of the generators (poly, weight) of total weight <= n."""
    out = []

    def recur(start, pol, wt):
        out.append(pol)
        for k in range(start, len(gens_w)):
            gk, wk = gens_w[k]
            if wt + wk <= n:
                recur(k, pol * gk, wt + wk)

    recur(0, R.one, 0)
    return out


def sec7():
    print("\n== 7. B2 on R^6")
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    p = list(sp.symbols("u1 v1 w1 u2 v2 w2"))
    uu = list(sp.symbols("a1 a2 a3"))
    al, gam = sp.symbols("alpha gamma")
    q1, q2, p1, p2 = q[:3], q[3:], p[:3], p[3:]
    pi = cross(p1, p2)
    l1 = cross(q1, p1)
    L = [x + y for x, y in zip(l1, cross(q2, p2))]
    qq = [x - y for x, y in zip(q1, q2)]
    vv = [x - y for x, y in zip(p1, p2)]
    qv = cross(qq, vv)
    # (i)
    sub = {q1[k]: q1[k] + al * p1[k] for k in range(3)}
    num = dot(cross(q1, uu), l1)
    ok = sp.expand(num.subs(sub, simultaneous=True) - num - al * dot(cross(p1, uu), l1)) == 0
    ok &= all(sp.expand(e.subs(sub, simultaneous=True) - e) == 0 for e in l1 + L)
    sub2 = {q1[k]: q1[k] + al * vv[k] for k in range(3)}
    sub2.update({q2[k]: q2[k] - al * vv[k] for k in range(3)})
    num2 = dot(cross(qq, uu), qv)
    ok &= sp.expand(num2.subs(sub2, simultaneous=True) - num2 - 2 * al * dot(cross(vv, uu), qv)) == 0
    ok &= all(sp.expand(e.subs(sub2, simultaneous=True) - e) == 0 for e in qv + L)
    rep("7i", ok, "q1 ↦ q1 + αp1 fixes ℓ1, L (and p, u) and adds α(p1×u)·ℓ1 to (q1×u)·ℓ1;  pair: (q1,q2) ↦ (q1+αv, q2−αv) "
        "[the shear X_a + X_b − 2X_c] fixes q×v, L and adds 2α(v×ω)·(q×v) to (q×ω)·(q×v)")
    # (ii)
    subc = {q1[k]: q1[k] + gam * p2[k] for k in range(3)}
    subc.update({q2[k]: q2[k] + gam * p1[k] for k in range(3)})
    ok = all(sp.expand(l1[k].subs(subc, simultaneous=True) - (l1[k] - gam * pi[k])) == 0 for k in range(3))
    ok &= sp.expand(dot(l1, p1)) == 0 and sp.expand(dot(pi, p1)) == 0
    line = [l1[k] + gam * pi[k] for k in range(3)]
    disc = 4 * dot(l1, pi) ** 2 - 4 * dot(pi, pi) * dot(l1, l1)      # discriminant of (ℓ1 + γπ)² in γ
    assert sp.expand(dot(line, line) - (dot(pi, pi) * gam**2 + 2 * dot(l1, pi) * gam + dot(l1, l1))) == 0
    ok &= sp.expand(disc + 4 * dot(p1, p1) * dot(l1, p2) ** 2) == 0
    # the two null points are l± = l1 + γ± π; they are independent iff γ+ ≠ γ− and l1 × π ≠ 0; l1 × π = p1 (l1·p2)
    ok &= all(sp.expand(cross(l1, pi)[k] - p1[k] * dot(l1, p2)) == 0 for k in range(3))
    # pair: first two shears move q×v along π
    suba = {q1[k]: q1[k] + gam * p1[k] for k in range(3)}
    subb = {q2[k]: q2[k] + gam * p2[k] for k in range(3)}
    ok &= all(sp.expand(qv[k].subs(suba, simultaneous=True) - (qv[k] - gam * pi[k])) == 0 for k in range(3))
    ok &= all(sp.expand(qv[k].subs(subb, simultaneous=True) - (qv[k] + gam * pi[k])) == 0 for k in range(3))
    ok &= sp.expand(dot(qv, vv)) == 0 and sp.expand(dot(pi, vv)) == 0
    line2 = [qv[k] + gam * pi[k] for k in range(3)]
    disc2 = 4 * dot(qv, pi) ** 2 - 4 * dot(pi, pi) * dot(qv, qv)
    assert sp.expand(dot(line2, line2) - (dot(pi, pi) * gam**2 + 2 * dot(qv, pi) * gam + dot(qv, qv))) == 0
    ok &= sp.expand(disc2 + 4 * dot(vv, vv) * dot(qv, p1) ** 2) == 0
    ok &= all(sp.expand(cross(qv, pi)[k] - vv[k] * dot(qv, p1)) == 0 for k in range(3))
    exact = []
    for twoE in (sp.Rational(-29, 5), 0):
        pt = dict(zip(p, shell_point(6, twoE)))
        pt.update({v: rg() for v in q})
        d1, d2 = sp.simplify(disc.subs(pt)), sp.simplify(disc2.subs(pt))
        exact.append(d1 != 0 and d2 != 0)
    ok &= all(exact)
    rep("7ii", ok, "in the fibre over (p, L): ℓ1 = ℓ1⁰ − γπ along the shear X_c (a line in p1^⊥); (ℓ1+γπ)² has discriminant "
        "−4a(ℓ1·p2)², and ℓ1×π = (ℓ1·p2)p1: for a ≠ 0, ℓ1·p2 ≠ 0 (exact Gaussian shell points, E = −2.9 and 0: both ≠ 0) the "
        "line meets the null cone of p1^⊥ in two independent null vectors, i.e. both null lines.  Pair: q×v moves along π ⊥ v "
        "under X_a, X_b; discriminant −4|v|²((q×v)·p1)², (q×v)×π = ((q×v)·p1)v: same conclusion")
    # (iii)
    def cm(a):
        e = unit(a)
        return sp.Matrix(3, 3, lambda i, j: sum(sp.LeviCivita(i, k, j) * e[k] for k in range(3)))

    g1 = [sp.diag(cm(a), sp.zeros(3)) for a in range(3)]
    g2 = [sp.Matrix(sp.BlockMatrix([[cm(a), -cm(a)], [-cm(a), cm(a)]])) / 2 for a in range(3)]
    basis = lie_closure(g1 + g2)
    okso = all(Bm.T == -Bm for Bm in basis)
    pE = shell_point(6, sp.Rational(-29, 5))
    p0 = shell_point(6, 0)
    rkE = crank([list(Bm * sp.Matrix(pE)) for Bm in basis])
    rk0 = crank([list(Bm * sp.Matrix(p0)) for Bm in basis])
    rk1 = crank([list(Bm * sp.Matrix(pE)) for Bm in lie_closure(g1)])
    rep("7iii", len(basis) == 15 and okso and rkE == 5 and rk0 == 5,
        f"Lie algebra generated by {{rotations of p1 at fixed p2}} ∪ {{rotations of v at fixed p1+p2}}: dimension {len(basis)}, "
        f"all antisymmetric (= so(6)); orbit dimension at a shell point: {rkE} (E = −2.9), {rk0} (E = 0) = dim M_E "
        f"(the p1-rotations alone: algebra dim 3, rank {rk1})")
    # (iv)
    for label, twoE in (("E = −2.9", sp.Rational(-29, 5)), ("E = 0", sp.Integer(0))):
        t0 = time.time()
        nb, rank, nL = helium_b2_count(QQ(twoE.p, twoE.q), 3, 4)
        rep("7iv " + label, nb - rank == nL,
            f"polynomials f(p, L), p-degree ≤ 3, total degree ≤ 4, modulo (p1²+p2²−2E) [{nb} normal forms]: the space with "
            f"p1×∂f/∂p1 ≡ 0 and v×(∂_{{p1}}−∂_{{p2}})f ≡ 0 on the shell has dimension {nb - rank}; the polynomials in L alone "
            f"number {nL}  ({time.time() - t0:.1f}s)")
        nb, rank, nL = helium_b2_count(QQ(twoE.p, twoE.q), 3, 4, use_pair=False)
        want = sum(sp.binomial(bb + 2, 2) * sp.binomial(4 - bb + 3, 3) for bb in range(4))
        rep("7iv control, nucleus only, " + label, nb - rank == want,
            f"with the nuclear condition only the solution space has dimension {nb - rank} = number of monomials p2^β L^γ in "
            f"the same degree range ({want}): polynomials in (p1², p2, L), e.g. a − b, survive")
    info("pole condition when ℓ1 is itself a variable (section 4, 'Z₁' and 'Z₁, Z₂'): s⁰ = f(p, ℓ1, …), u = ∂f/∂p1 at fixed ℓ1;")
    info("  on {ℓ1·ℓ1 = 0} ∩ {q1×p1 = ℓ1}: q1 = p1×ℓ1/a + αp1, (q1×u)·ℓ1 = (p1·u)(ℓ1·ℓ1)/a + α u·(ℓ1×p1), so the condition is")
    info("  u·(ℓ1×p1) ≡ 0 on {ℓ1·ℓ1 = 0, ℓ1·p1 = 0} ∩ shell   (equivalently u·ℓ1 = 0 there; on the null cone ℓ1×p1 = ±i√a ℓ1).")
    # verify the identity used in the info lines
    l = list(sp.symbols("l1 l2 l3"))
    a = dot(p1, p1)
    q1sol = [cross(p1, l)[k] / a + al * p1[k] for k in range(3)]
    e1 = sp.expand(sp.numer(sp.together(dot(cross(q1sol, uu), l) - (dot(p1, uu) * dot(l, l) / a - dot(p1, l) * dot(l, uu) / a
                                                                    + al * dot(uu, cross(l, p1))))))
    e2 = [sp.expand(sp.numer(sp.together(cross(q1sol, p1)[k] - (l[k] - p1[k] * dot(l, p1) / a)))) for k in range(3)]
    rep("7v", e1 == 0 and e2 == [0, 0, 0], "identity behind the pole condition with ℓ1 a variable: q1 = p1×ℓ1/a + αp1 solves "
        "q1×p1 = ℓ1 (when ℓ1·p1 = 0) and (q1×u)·ℓ1 = (p1·u)(ℓ1·ℓ1)/a − (p1·ℓ1)(ℓ1·u)/a + α u·(ℓ1×p1)")

    # hydrogen control: f(p, l) on {l.p = 0, p.p = 2E}
    def I0h(g):
        return [dot(g[3:6], g[0:3]), dot(g[0:3], g[0:3]) + 1]            # 2E = -1

    def condh(f, g):
        lp = cross(g[3:6], g[0:3])
        return sum(f.diff(g[k]) * lp[k] for k in range(3))

    def knownh(g, n, R):
        A = cross(g[0:3], g[3:6])
        return weighted_products([(g[3], 1), (g[4], 1), (g[5], 1), (A[0], 2), (A[1], 2), (A[2], 2)], n, R)

    def extrah(g, n, R):
        l2 = dot(g[3:6], g[3:6])
        return [l2 * R({m: QQ(1)}) for m in multiindices(6, n - 2)]

    for n in (3, 4, 5):
        t0 = time.time()
        kmod, dk, okk, nm, dk2 = control_count("p1 p2 p3 l1 l2 l3", None, I0h, [(condh, lambda g: [dot(g[3:6], g[3:6])])], knownh, n, extrah)
        rep(f"7vi hydrogen control, degree ≤ {n}", okk and kmod == dk2,
            f"f(p, ℓ) of degree ≤ {n} on {{ℓ·p = 0, p² = 2E = −1}} with u·(ℓ×p) ≡ 0 on ℓ·ℓ = 0: dimension {kmod} modulo the ideal; "
            f"span of the polynomials in ℓ and p×ℓ (symbols of U(so(4))): {dk}; these together with the multiples (ℓ·ℓ)·g(p,ℓ), which pass "
            f"trivially: {dk2}"
            + ("  [= known algebra]" if kmod == dk else f"  [NECESSARY ONLY: {kmod - dk} survivors beyond U(so(4)), e.g. (ℓ·ℓ)×(harmonic cubic in p)]")
            + f"  ({time.time() - t0:.1f}s)")
    # two nuclei: f(p1, p2, l1, l2)
    def I0he(twoE):
        return lambda g: [dot(g[6:9], g[0:3]), dot(g[9:12], g[3:6]), dot(g[0:6], g[0:6]) - twoE]

    def c1(f, g):
        lp = cross(g[6:9], g[0:3])
        return sum(f.diff(g[k]) * lp[k] for k in range(3))

    def c2(f, g):
        lp = cross(g[9:12], g[3:6])
        return sum(f.diff(g[3 + k]) * lp[k] for k in range(3))

    def knownhe(g, n, R):
        A1, A2 = cross(g[0:3], g[6:9]), cross(g[3:6], g[9:12])
        gw = [(v, 1) for v in g[6:12]] + [(v, 2) for v in A1 + A2] + [(dot(g[0:3], g[0:3]) - dot(g[3:6], g[3:6]), 2)]
        return weighted_products(gw, n, R)

    names = "p1x p1y p1z p2x p2y p2z l1x l1y l1z l2x l2y l2z"
    for label, twoE in (("E = −2.9", QQ(-29, 5)), ("E = 0", QQ(0))):
        for n in (2, 3):
            t0 = time.time()
            kmod, dk, okk, nm, _ = control_count(names, None, I0he(twoE),
                                              [(c1, lambda g: [dot(g[6:9], g[6:9])]), (c2, lambda g: [dot(g[9:12], g[9:12])])],
                                              knownhe, n)
            rep(f"7vii (Z₁,Z₂) control, {label}, degree ≤ {n}", okk and kmod >= dk,
                f"f(p, ℓ1, ℓ2) of degree ≤ {n} modulo (ℓ1·p1, ℓ2·p2, shell) with both nuclear pole conditions: dimension {kmod}; "
                f"span of the polynomials in ℓ1, ℓ2, p1×ℓ1, p2×ℓ2, a − b: {dk}; all known symbols pass: {okk}"
                + ("" if kmod == dk else "  [first-order test is necessary only: MORE survive than the known algebra]")
                + f"  ({time.time() - t0:.1f}s)")
    # explicit non-symmetries must fail
    R, *g = ring(names, QQ, order=grevlex)
    twoE = QQ(-29, 5)
    I0 = I0he(twoE)(g)
    G1 = gb_low(I0 + [dot(g[6:9], g[6:9])], R)
    G2 = gb_low(I0 + [dot(g[9:12], g[9:12])], R)
    pi_ = cross(g[0:3], g[3:6])
    Ltot = [x + y for x, y in zip(g[6:9], g[9:12])]
    bad = {"p1x": g[0], "c = p1·p2": dot(g[0:3], g[3:6]), "π_z": pi_[2], "(p1×ℓ2)_x": cross(g[0:3], g[9:12])[0],
           "p2·ℓ1": dot(g[3:6], g[6:9])}
    good = {"a − b": dot(g[0:3], g[0:3]) - dot(g[3:6], g[3:6]), "(p1×ℓ1)_x": cross(g[0:3], g[6:9])[0], "ℓ1_z": g[8], "ℓ2_x": g[9],
            "(p2×ℓ2)_y": cross(g[3:6], g[9:12])[1], "L_x L_z": Ltot[0] * Ltot[2], "ℓ1_x (p2×ℓ2)_z": g[6] * cross(g[3:6], g[9:12])[2]}
    passes = lambda f: c1(f, g).rem(G1) == 0 and c2(f, g).rem(G2) == 0
    okg = all(passes(f) for f in good.values())
    okb = not any(passes(f) for f in bad.values())
    rep("7viii", okg and okb, "(Z₁,Z₂) pole conditions on explicit symbols: pass: " + ", ".join(good) + ";  fail: " + ", ".join(bad))


# ======================================================================================== section 8
def sec8():
    print("\n== 8. symbols of products of L̂ components; P(L) not divisible by T − E")
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    p = list(sp.symbols("u1 v1 w1 u2 v2 w2"))
    s = sp.Symbol("s")
    L = [sp.expand(x + y) for x, y in zip(cross(q[:3], p[:3]), cross(q[3:], p[3:]))]
    u = sp.Function("u")(*q)
    okd = all(sp.expand(apply_symbol(L[k], u, q, p) - (-I) * (dot(cross(q[:3], [sp.diff(u, v) for v in q[:3]]), unit(k))
                                                              + dot(cross(q[3:], [sp.diff(u, v) for v in q[3:]]), unit(k)))) == 0
              for k in range(3))
    words = [(0, 1), (1, 0), (2, 2), (0, 1, 2), (2, 0, 0), (1, 2, 1), (0, 0, 1, 2)]
    ok = True
    for wd in words:
        sym = L[wd[-1]]
        for k in reversed(wd[:-1]):
            sym = compose(L[k], sym, q, p)
        scaled = sp.Poly(sp.expand(sym.subs({v: s * v for v in q}, simultaneous=True)), s)
        top = scaled.coeff_monomial(s ** len(wd))
        ok &= scaled.degree() == len(wd) and sp.expand(top - sp.prod([L[k] for k in wd])) == 0
    com = sp.expand(compose(L[0], L[1], q, p) - compose(L[1], L[0], q, p) - I * L[2])
    rep("8a", okd and ok and com == 0, "symbol of L̂_k is L_k (no ordering term); for the ordered products "
        + ", ".join("L̂" + "".join("xyz"[k] for k in wd) for wd in words)
        + " the part of top degree d = (number of factors) is the product of the symbols and all other parts have lower degree; "
        "sym([L̂_x, L̂_y]) = i L_z")
    # p ↦ L(q, p) restricted to M_E is dominant onto C^3 for generic q
    JL = sp.Matrix([[sp.diff(F, v) for v in p] for F in L])
    res = []
    for twoE in (sp.Rational(-29, 5), 0):
        pv = shell_point(6, twoE)
        pt = dict(zip(p, pv))
        pt.update({v: rq() for v in q})
        A = JL.subs(pt)
        # tangent space of M_E at p: kernel of p^T; rank of JL on it = rank [JL; p^T] − 1
        rk = crank(A.tolist() + [pv]) - 1
        res.append(rk)
    rep("8b", res == [3, 3], f"rank of d_p L(q, ·) on T M_E at a shell point: {res} (E = −2.9, E = 0): p ↦ L(q,p) maps M_E "
        "dominantly onto C³, so P(L(q,p)) ∈ (T − E) only for P = 0, and a rational P with P∘L polynomial on M_E is a polynomial")


# ======================================================================================== frames
def harmonic_basis(j, X):
    mons = [m for m in itertools.product(range(j + 1), repeat=3) if sum(m) == j]
    if j == 0:
        return [sp.Integer(1)]
    if j == 1:
        return list(X)
    low = [m for m in itertools.product(range(j - 1), repeat=3) if sum(m) == j - 2]
    M = sp.zeros(len(low), len(mons))
    for c, m in enumerate(mons):
        mono = sp.prod([X[k] ** m[k] for k in range(3)])
        lapm = sum(sp.diff(mono, v, 2) for v in X)
        if lapm == 0:
            continue
        lp = sp.Poly(lapm, *X)
        for mm, cf in lp.terms():
            M[low.index(mm), c] = cf
    ns = M.nullspace()
    out = []
    for v in ns:
        v = v * sp.ilcm(*[sp.Rational(e).q for e in v])
        out.append(sp.expand(sum(v[c] * sp.prod([X[k] ** m[k] for k in range(3)]) for c, m in enumerate(mons))))
    assert len(out) == 2 * j + 1
    return out


def coeff_matrix(polys, X, j):
    mons = [m for m in itertools.product(range(j + 1), repeat=3) if sum(m) == j]
    M = sp.zeros(len(polys), len(mons))
    for r, f in enumerate(polys):
        if f == 0:
            continue
        for mm, cf in sp.Poly(f, *X).terms():
            M[r, mons.index(mm)] = cf
    return M


def rep_matrices(j, X, hb):
    """J_a with zeta_a h_mu = sum_nu (J_a)_{mu nu} h_nu,  zeta_a = (e_a × x).∇."""
    if j == 0:
        return [sp.zeros(1, 1)] * 3
    Hm = coeff_matrix(hb, X, j)
    pinv = Hm.T * (Hm * Hm.T).inv()
    Js = []
    for a in range(3):
        v = cross(unit(a), X)
        zh = [sp.expand(sum(v[k] * sp.diff(h, X[k]) for k in range(3))) for h in hb]
        Zm = coeff_matrix(zh, X, j)
        Ja = Zm * pinv
        assert Ja * Hm == Zm
        Js.append(Ja)
    return Js


def polar(h, vecs, X):
    """polar form of the homogeneous polynomial h: (1/j!) prod_k (v_k.∇) h."""
    f = h
    for v in vecs:
        f = sum(v[k] * sp.diff(f, X[k]) for k in range(3))
    return sp.expand(f / sp.factorial(len(vecs)))


def frame(j, q1, q2, X, hb):
    """Y[mu][i]: natural covariants q1^k q2^(j-k) (k = 0..j), then unnatural q1^k q2^(j-1-k) (q1×q2) (k = 0..j-1)."""
    w = cross(q1, q2)
    cols, par = [], []
    for k in range(j + 1):
        cols.append([q1] * k + [q2] * (j - k))
        par.append((-1) ** j)
    for k in range(j):
        cols.append([q1] * k + [q2] * (j - 1 - k) + [w])
        par.append((-1) ** (j - 1))
    Y = sp.Matrix(len(hb), len(cols), lambda mu, i: polar(hb[mu], cols[i], X) if j else sp.Integer(1))
    return Y, par


def sec9():
    print("\n== 9. calculus on the sector frames")
    X = list(sp.symbols("x y z"))
    a_, psi, Vf = sp.Function("a")(*X), sp.Function("psi")(*X), sp.Function("V")(*X)
    E = sp.Symbol("E")
    Hop = lambda f: -sum(sp.diff(f, v, 2) for v in X) / 2 + (Vf - E) * f
    d = sp.expand(Hop(a_ * psi) - (a_ * Hop(psi) - sum(sp.diff(a_, v) * sp.diff(psi, v) for v in X) - sum(sp.diff(a_, v, 2) for v in X) / 2 * psi))
    rep("9a", d == 0, "H(aψ) = a·Hψ − ∇a·∇ψ − ½(Δa)ψ (generic a, ψ, V)")
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    q1, q2 = q[:3], q[3:]
    xi = list(sp.symbols("xi1 xi2 xi3"))
    r1, r2, r12 = sp.symbols("r1 r2 r12", positive=True)
    qq = [x - y for x, y in zip(q1, q2)]
    pC1 = [xi[0] * q1[k] / r1 + xi[2] * qq[k] / r12 for k in range(3)]
    pC2 = [xi[1] * q2[k] / r2 - xi[2] * qq[k] / r12 for k in range(3)]
    Lc = [sp.expand(x + y) for x, y in zip(cross(q1, pC1), cross(q2, pC2))]
    rep("9b", Lc == [0, 0, 0], "p = Σ_j ξ_j ∇r_j (p1 = ξ1 q̂1 + ξ3 q̂12, p2 = ξ2 q̂2 − ξ3 q̂12) has L(q,p) = 0: the 3-dimensional fibre of C over q")
    zeta = lambda a, F: sum(cross(unit(a), q1)[k] * sp.diff(F, q1[k]) + cross(unit(a), q2)[k] * sp.diff(F, q2[k]) for k in range(3))
    out = {}
    for j in (0, 1, 2, 3):
        hb = harmonic_basis(j, X)
        Js = rep_matrices(j, X, hb)
        Y, par = frame(j, q1, q2, X, hb)
        n = 2 * j + 1
        pt = {v: rq() for v in q}
        Y0 = Y.subs(pt)
        detok = Y0.det() != 0
        # constant matrices of E1 = q1.d1, E2 = q2.d2, P12 = q2.d1, P21 = q1.d2 on the frame
        ops = {"E1": lambda F: dot(q1, [sp.diff(F, v) for v in q1]), "E2": lambda F: dot(q2, [sp.diff(F, v) for v in q2]),
               "P12": lambda F: dot(q2, [sp.diff(F, v) for v in q1]), "P21": lambda F: dot(q1, [sp.diff(F, v) for v in q2])}
        Cm, okc = {}, True
        for nm, op in ops.items():
            OY = Y.applyfunc(lambda e: sp.expand(op(e)))
            Cm[nm] = Y0.inv() * OY.subs(pt)                       # candidate constant matrix (from one point)
            okc &= (Y * Cm[nm] - OY).applyfunc(sp.expand) == sp.zeros(n, n)   # identity in q
            okc &= all(par[i] == par[k] for i in range(n) for k in range(n) if Cm[nm][k, i] != 0)   # parity blocks
        M1, M2, M12 = Cm["E1"] / r1, Cm["E2"] / r2, (Cm["E1"] + Cm["E2"] - Cm["P12"] - Cm["P21"]) / r12
        ic1 = xi[0] * M1 + xi[1] * M2 + xi[2] * M12                 # = i c¹  (c¹ = symbol of −Σ_j M^j ∂_j)
        DY = Y.applyfunc(lambda e: sum(pC1[k] * sp.diff(e, q1[k]) + pC2[k] * sp.diff(e, q2[k]) for k in range(3)))
        okD = (DY - Y * ic1).applyfunc(lambda e: sp.expand(sp.together(e))) == sp.zeros(n, n)
        okL = all(sp.expand(sum(sp.diff(e, v, 2) for v in q)) == 0 for e in Y)
        okJ = all((Y.applyfunc(lambda e: sp.expand(zeta(a, e))) - Js[a] * Y).applyfunc(sp.expand) == sp.zeros(n, n) for a in range(3))
        okcom = j == 0 or (Js[0] * Js[1] - Js[1] * Js[0] == Js[2] and Js[1] * Js[2] - Js[2] * Js[1] == Js[0]
                           and sum((Ja * Ja for Ja in Js), sp.zeros(n, n)) == -j * (j + 1) * sp.eye(n))
        out[j] = (detok, okc, okD, okL, okJ, okcom)
        rep(f"9c j={j}", all(out[j]),
            f"frame Y_μi ({n}×{n}: μ = harmonic components, i = covariants q1^k q2^(j−k) [parity (−1)^j] and q1^k q2^(j−1−k)(q1×q2) "
            f"[parity (−1)^(j−1)]): det ≠ 0 at a rational point; E1, E2, q2·∂1, q1·∂2 act by constant matrices, parity-block "
            f"diagonal; D Y = i Y c¹ on C with i c¹ = ξ1 C_E1/r1 + ξ2 C_E2/r2 + ξ3 (C_E1 + C_E2 − C_P12 − C_P21)/r12 (function of r, ξ only); "
            f"ΔY = 0 so c⁰ = 0; ζ_aY = 𝒥_aY with constant 𝒥_a, [𝒥_x,𝒥_y] = 𝒥_z, Σ𝒥² = −j(j+1)")
    Y1, _ = frame(1, q1, q2, X, harmonic_basis(1, X))
    w = cross(q1, q2)
    rep("9d", Y1 == sp.Matrix([[q2[m], q1[m], w[m]] for m in range(3)]) and sp.expand(Y1.det() + dot(w, w)) == 0,
        "the j = 1 frame is [q2 q1 q1×q2] (columns), det = −|q1×q2|²: invertible off the collinear set; "
        "S: Y = 1; P°: columns q1, q2; Pᵉ: column q1×q2")
    info("sign conventions: H_𝒮 = H_S·1 + C, (Cφ)_k = −Σ_{j,i} M^j_{ki} ∂_jφ_i, ∇Y_i·∇r_j = Σ_k Y_k M^j_{ki}; c¹ = −iΣ_j M^jξ_j; c⁰ = 0.")


# ======================================================================================== section 10
def sec10():
    print("\n== 10. B2 on the constraint surface C")
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    q1, q2 = q[:3], q[3:]
    xi = list(sp.symbols("xi1 xi2 xi3"))
    r1, r2, r12 = sp.symbols("r1 r2 r12", positive=True)
    uu = list(sp.symbols("a1 a2 a3"))
    qq = [x - y for x, y in zip(q1, q2)]
    p1 = [xi[0] * q1[k] / r1 + xi[2] * qq[k] / r12 for k in range(3)]
    p2 = [xi[1] * q2[k] / r2 - xi[2] * qq[k] / r12 for k in range(3)]
    vv = [x - y for x, y in zip(p1, p2)]
    pi = cross(p1, p2)
    l1 = cross(q1, p1)
    qv = cross(qq, vv)
    z = lambda vec: all(sp.expand(sp.together(e)) == 0 for e in vec)
    ok = z(cross(l1, pi)) and z(cross(qv, pi)) and z(cross(cross(q1, q2), pi))
    # simple pole: (q1×u)·l1/|l1|² = (q1×u)·π/(l1·π) on C
    ok &= sp.expand(sp.together(dot(cross(q1, uu), l1) * dot(l1, pi) - dot(cross(q1, uu), pi) * dot(l1, l1))) == 0
    ok &= sp.expand(sp.together(dot(cross(qq, uu), qv) * dot(qv, pi) - dot(cross(qq, uu), pi) * dot(qv, qv))) == 0
    rep("10a", ok, "on C (p = Σξ_j∇r_j): ℓ1, q×v, q1×q2 are all parallel to π;  (q1×u)·ℓ1/|ℓ1|² = (q1×u)·π/(ℓ1·π) and "
        "(q×ω)·(q×v)/|q×v|² = (q×ω)·π/((q×v)·π): simple poles along ℓ1·π = 0, (q×v)·π = 0")
    # the pole loci and the conditions
    P = list(sp.symbols("u1 v1 w1 u2 v2 w2"))
    P1, P2 = P[:3], P[3:]
    al, be, ga, de = sp.symbols("alpha beta gamma delta")
    PI = cross(P1, P2)
    V = [x - y for x, y in zip(P1, P2)]
    qa, qb = [al * v for v in P1], [be * v for v in P2]
    okn = [sp.expand(x + y) for x, y in zip(cross(qa, P1), cross(qb, P2))] == [0, 0, 0] and cross(qa, P1) == [0, 0, 0]
    okn &= sp.expand(dot(cross(qa, uu), PI) - al * dot(PI, cross(P1, uu))) == 0
    okn &= all(sp.expand(cross(qa, qb)[k] - al * be * PI[k]) == 0 for k in range(3))
    # pair: q = γ v, q2 = −γ p1·(…): solve L = 0 with q1 = q2 + γ v, q2 = −γ p1 + δ (p1+p2)  [q2 × (p1+p2) = −γ π]
    W = [x + y for x, y in zip(P1, P2)]
    qb2 = [-ga * P1[k] + de * W[k] for k in range(3)]
    qa2 = [qb2[k] + ga * V[k] for k in range(3)]
    okp = [sp.expand(x + y) for x, y in zip(cross(qa2, P1), cross(qb2, P2))] == [0, 0, 0]
    okp &= [sp.expand(e) for e in cross([x - y for x, y in zip(qa2, qb2)], V)] == [0, 0, 0]
    okp &= sp.expand(dot(cross([x - y for x, y in zip(qa2, qb2)], uu), PI) - ga * dot(PI, cross(V, uu))) == 0
    c12 = cross(qa2, qb2)
    coef = ga * (2 * de - ga)
    okp &= all(sp.expand(c12[k] - coef * PI[k]) == 0 for k in range(3))
    rep("10b", okn and okp, "nuclear divisor of C: q1 = αp1, q2 = βp2 (L = 0, ℓ1 = 0, q1×q2 = αβπ ≠ 0), numerator (q1×u)·π = α π·(p1×u);  "
        f"pair divisor: q1 − q2 = γv, q2 = −γp1 + δ(p1+p2) (L = 0, q×v = 0, q1×q2 = ({coef})π), numerator (q×ω)·π = γ π·(v×ω): "
        "regularity gives π·(p1×∂f/∂p1) = 0 and π·(v×(∂_{p1}−∂_{p2})f) = 0, each on a 8-dimensional (codimension-1) family")
    # planar slice
    Jm = sp.Matrix([[0, -1], [1, 0]])
    R1 = sp.diag(Jm, sp.zeros(2))
    R2 = sp.Matrix(sp.BlockMatrix([[Jm, -Jm], [-Jm, Jm]])) / 2
    basis = lie_closure([R1, R2])
    rks = []
    for twoE in (sp.Rational(-29, 5), 0):
        pv = shell_point(4, twoE)
        rks.append((crank([list(Bm * sp.Matrix(pv)) for Bm in basis]), crank([list(Bm * sp.Matrix(pv)) for Bm in (R1, R2)])))
    cplx = sp.diag(Jm, Jm)
    rep("10c", len(basis) == 4 and all(r[0] == 3 for r in rks) and all(Bm * cplx == cplx * Bm for Bm in basis),
        f"planar slice p ∈ C⁴, p·p = 2E: the two planar rotation fields generate a Lie algebra of dimension {len(basis)} "
        f"(commuting with the complex structure: u(2) ≅ gl(2) ⊂ so(4)); orbit dimension at a Gaussian shell point: {rks[0][0]} "
        f"(E = −2.9), {rks[1][0]} (E = 0) = dimension of the slice (the two fields alone span {rks[0][1]}, {rks[1][1]} directions)")
    # f = F(direction of π)
    px, py, pz = sp.symbols("P1 P2 P3")
    c = dot(P1, P2)

    def conds(F):
        sub = dict(zip((px, py, pz), PI))
        f = F.subs(sub)
        u = [sp.diff(f, v) for v in P1]
        w = [sp.diff(f, v1) - sp.diff(f, v2) for v1, v2 in zip(P1, P2)]
        return sp.simplify(dot(PI, cross(P1, u))), sp.simplify(dot(PI, cross(V, w)))

    n2 = px**2 + py**2 + pz**2
    good = [px / pz, px * py / n2, pz / sp.sqrt(n2), (px**3 - 2 * py * pz**2) / (n2 * pz)]
    okg = all(conds(F) == (0, 0) for F in good)
    cb = conds(pz)
    okb = sp.expand(cb[0] + c * PI[2]) == 0 and sp.expand(cb[1] + (dot(P1, P1) - dot(P2, P2)) * PI[2]) == 0
    rep("10d", okg and okb, "f = F(π) homogeneous of degree 0 (π_x/π_z, π_xπ_y/π², π_z/√(π·π), …) satisfies both planar conditions "
        "identically; f = π_z does not: π·(p1×∂f/∂p1) = −c π_z, π·(v×(∂_{p1}−∂_{p2})f) = −(a−b) π_z "
        "(general F: −c π·∇F and −(a−b) π·∇F, Euler)")


# ======================================================================================== sections 11, 12, 14
class Six:
    """functions of q ∈ R^6 and W = |q1×q2| (W² = N)."""

    def __init__(self):
        self.q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
        self.q1, self.q2 = self.q[:3], self.q[3:]
        self.W = sp.Symbol("W")
        self.c = cross(self.q1, self.q2)
        self.N = sp.expand(dot(self.c, self.c))
        self.n = [ci / self.W for ci in self.c]
        self.I = sp.Matrix(3, 3, lambda a, b: (dot(self.q, self.q) if a == b else 0) - self.q1[a] * self.q1[b] - self.q2[a] * self.q2[b])

    def d(self, F, v):
        return sp.diff(F, v) + sp.diff(F, self.W) * sp.diff(self.N, v) / (2 * self.W)

    def zeta(self, a, F):
        e = unit(a)
        return sum(cross(e, self.q1)[k] * self.d(F, self.q1[k]) + cross(e, self.q2)[k] * self.d(F, self.q2[k]) for k in range(3))

    def lap(self, F):
        return sum(self.d(self.d(F, v), v) for v in self.q)

    def grad(self, F):
        return [self.d(F, v) for v in self.q]

    def zero(self, expr, pts=0):
        """exact zero test modulo W² = N: symbolic (pts = 0) or at pts random rational points (W kept symbolic)."""
        if pts == 0:
            num = sp.numer(sp.together(expr))
            return sp.expand(sp.rem(sp.expand(num), self.W**2 - self.N, self.W)) == 0
        for _ in range(pts):
            pt = {v: rq() for v in self.q}
            num = sp.numer(sp.together(expr.subs(pt)))
            if sp.expand(sp.rem(sp.expand(num), self.W**2 - self.N.subs(pt), self.W)) != 0:
                return False
        return True


def sec11():
    print("\n== 11. vertical calculus for F(n̂), n̂ = q1×q2/|q1×q2|")
    S = Six()
    q1, q2, n = S.q1, S.q2, S.n
    Fs = {"n_z": n[2], "n_x n_z": n[0] * n[2], "n_z²": n[2] ** 2, "n_x³ − n_y": n[0] ** 3 - n[1]}
    qq = [x - y for x, y in zip(q1, q2)]
    ok = True
    for F in Fs.values():
        g = S.grad(F)
        ok &= S.zero(dot(q1, g[:3])) and S.zero(dot(q2, g[3:])) and S.zero(dot(qq, [a - b for a, b in zip(g[:3], g[3:])]))
        ok &= S.zero(sum(n[a] * S.zeta(a, F) for a in range(3)))
    rep("11a", ok, "∇F·∇r1 = ∇F·∇r2 = ∇F·∇r12 = 0 for F = " + ", ".join(Fs) + " (symbolic, mod W² = |q1×q2|²): p·∇_qF = 0 on C "
        "(p = Σξ_j∇r_j), F(n̂) is constant on free orbits in C; also Σ n_a ζ_a F = 0")
    Iadj, Idet = S.I.adjugate(), S.I.det()
    okI = sp.expand(Idet - dot(S.q, S.q) * S.N) == 0
    Zvec = [cross(unit(a), q1) + cross(unit(a), q2) for a in range(3)]
    okI &= all(sp.expand(dot(Zvec[a], Zvec[b]) - S.I[a, b]) == 0 for a in range(3) for b in range(3))
    rep("11b", okI, "rotation fields Z_a = (e_a×q1, e_a×q2): Z_a·Z_b = I_ab (inertia tensor ρ²1 − q1q1ᵀ − q2q2ᵀ), det I = ρ²|q1×q2|²")
    ok = True
    t0 = time.time()
    for nm, F in Fs.items():
        zz = [[S.zeta(a, S.zeta(b, F)) for b in range(3)] for a in range(3)]
        ok &= S.zero(S.lap(F) * Idet - sum(Iadj[a, b] * zz[a][b] for a in range(3) for b in range(3)), pts=3)
        # ∇F = Σ I⁻¹_ab (ζ_aF) Z_b  (vertical)
        g = S.grad(F)
        za = [S.zeta(a, F) for a in range(3)]
        ok &= all(S.zero(g[k] * Idet - sum(Iadj[a, b] * za[a] * Zvec[b][k] for a in range(3) for b in range(3)), pts=2) for k in range(6))
    rep("11c", ok, "ΔF = Σ_ab (I⁻¹)_ab ζ_aζ_bF and ∇F = Σ_ab (I⁻¹)_ab (ζ_aF) Z_b for the same F "
        f"(exact at random rational points, W = |q1×q2| kept algebraic)  ({time.time() - t0:.1f}s)")
    X = list(sp.symbols("x y z"))
    ok = True
    Ys = [q1[0], q2[2], S.c[1], q1[0] * q2[1] + q1[1] * q2[0], q1[2] * S.c[0] + q1[0] * S.c[2]]
    for F in list(Fs.values())[:3]:
        g = S.grad(F)
        za = [S.zeta(a, F) for a in range(3)]
        for Yv in Ys:
            gy = [sp.diff(Yv, v) for v in S.q]
            zy = [S.zeta(a, Yv) for a in range(3)]
            ok &= S.zero(dot(g, gy) * Idet - sum(Iadj[a, b] * za[a] * zy[b] for a in range(3) for b in range(3)), pts=2)
    rep("11d", ok, "∇F·∇Y = Σ_ab (I⁻¹)_ab (ζ_aF)(ζ_bY) for Y = q1_x, q2_z, (q1×q2)_y and two j = 2 components (exact at random rational points)")
    # end to end: Δ(FY) − FΔY = Σ I⁻¹_ab h_ab Y for the j = 1 frame and a row F
    hb = harmonic_basis(1, X)
    Js = rep_matrices(1, X, hb)
    Y, par = frame(1, q1, q2, X, hb)
    Frow = sp.Matrix([[n[2], n[0] * n[2], n[1] ** 2 - n[0]]])
    zF = [Frow.applyfunc(lambda e: S.zeta(a, e)) for a in range(3)]
    zzF = [[zF[b].applyfunc(lambda e: S.zeta(a, e)) for b in range(3)] for a in range(3)]
    h = [[(zzF[a][b] + zzF[b][a]) / 2 + zF[a] * Js[b] + zF[b] * Js[a] for b in range(3)] for a in range(3)]
    Psi = Frow * Y
    ok = True
    for i in range(3):
        lhs = S.lap(Psi[0, i])
        rhs = sum(Iadj[a, b] * (h[a][b] * Y[:, i])[0, 0] for a in range(3) for b in range(3))
        ok &= S.zero(lhs * Idet - rhs, pts=2)
    rep("11e", ok, "end to end (j = 1 frame, row F = (n_z, n_xn_z, n_y² − n_x)):  Δ(FY) − FΔY = ΔF·Y + 2∇F·∇Y = Σ_ab (I⁻¹)_ab h_ab Y  "
        "with h_ab = ½(ζ_aζ_b + ζ_bζ_a)F + (ζ_aF)𝒥_b + (ζ_bF)𝒥_a (row F, 𝒥 multiplying on the right): the right side of the "
        "degree −2 equation is as stated")


def planar_orbit(twoE):
    """Gaussian-rational planar orbit on C ∩ shell: (q1, q2, p1, p2) ∈ (C²)⁴ with q1∧p1 + q2∧p2 = 0, p·p = 2E."""
    wedge = lambda a, b: a[0] * b[1] - a[1] * b[0]
    while True:
        p = shell_point(4, twoE)
        p1, p2 = p[:2], p[2:]
        q = [rg(), rg(), rg()]
        # solve q1∧p1 + q2∧p2 = 0 for the last coordinate q2y: q1x p1y − q1y p1x + q2x p2y − q2y p2x = 0
        if p2[0] == 0:
            continue
        q2y = sp.nsimplify(sp.simplify((q[0] * p1[1] - q[1] * p1[0] + q[2] * p2[1]) / p2[0]))
        q1, q2 = q[:2], [q[2], q2y]
        if sp.simplify(wedge(q1, p1) + wedge(q2, p2)) == 0 and sp.simplify(wedge(p1, p2)) != 0:
            return q1, q2, p1, p2


def collinear_orbit(twoE, q1=(3, 4), c=sp.Rational(-2, 3), beta=None):
    """planar orbit on C ∩ shell starting at the collinear configuration q2 = c q1 (|q1| = 5 rational).
    fibre of C over q: p1 = μ q1 − c p2;  p2 = α e + β e⊥ (e = q1/|q1|);  2T = X² + α² + (1+c²)β², X = μ|q1| − cα."""
    e, ep = [sp.Rational(3, 5), sp.Rational(4, 5)], [sp.Rational(-4, 5), sp.Rational(3, 5)]
    while True:
        be = rg() if beta is None else beta
        rest = sp.expand(twoE - (1 + c**2) * be**2)
        s = rg()
        X = sp.nsimplify(sp.simplify((s + rest / s) / 2))
        al = sp.nsimplify(sp.simplify((s - rest / s) / (2 * I)))
        p2 = [sp.expand(al * e[k] + be * ep[k]) for k in range(2)]
        p1 = [sp.expand(X * e[k] - c * be * ep[k]) for k in range(2)]         # μ q1 − c p2
        q1v, q2v = list(q1), [c * v for v in q1]
        wedge = lambda a, b: a[0] * b[1] - a[1] * b[0]
        if sp.simplify(wedge(q1v, p1) + wedge(q2v, p2)) == 0 and sp.simplify(dot(p1 + p2, p1 + p2) - twoE) == 0:
            return q1v, q2v, p1, p2, be


def sec12():
    print("\n== 12. residues at the collinear configurations of a planar orbit")
    x1, y1, x2, y2 = sp.symbols("x1 y1 x2 y2")
    q1, q2 = [x1, y1, 0], [x2, y2, 0]
    Im = sp.Matrix(3, 3, lambda a, b: (dot(q1, q1) + dot(q2, q2) if a == b else 0) - q1[a] * q1[b] - q2[a] * q2[b])
    Mm = sp.Matrix(2, 2, lambda a, b: q1[a] * q1[b] + q2[a] * q2[b])
    Nn = x1 * y2 - y1 * x2
    Iinv = Im.inv()
    ok = (Iinv[:2, :2] - Mm / Nn**2).applyfunc(sp.simplify) == sp.zeros(2, 2)
    ok &= sp.simplify(Iinv[2, 2] - 1 / (dot(q1, q1) + dot(q2, q2))) == 0 and Iinv[0, 2] == 0 and Iinv[1, 2] == 0
    rep("12a", ok, "planar configuration (plane ⊥ n̂): I⁻¹ = n̂n̂ᵀ/ρ² ⊕ M/N², M = q1q1ᵀ + q2q2ᵀ (2×2), N = q1∧q2 (det M = N²); no mixed n̂–plane entries")
    t, tp, tm, m0, m1, m2, pi_ = sp.symbols("t t_p t_m m0 m1 m2 pi")
    mt = m0 + m1 * t + m2 * t**2
    res = sp.residue(mt / (pi_**2 * (t - tp) ** 2 * (t - tm) ** 2), t, tp)
    f1 = (sp.diff(mt, t).subs(t, tp) * (tp - tm) - 2 * mt.subs(t, tp)) / (pi_**2 * (tp - tm) ** 3)
    N0, N1 = pi_ * tp * tm, -pi_ * (tp + tm)
    f2 = -(2 * m0 * pi_ - m1 * N1 + 2 * m2 * N0) / (pi_**3 * (tp - tm) ** 3)
    rep("12b", sp.simplify(res - f1) == 0 and sp.simplify(res - f2) == 0,
        "Res_{t₊} m(t)/N(t)² = [m′(t₊)(t₊−t₋) − 2m(t₊)]/(π²(t₊−t₋)³) (README formula, correct) = −(2m₀N₂ − m₁N₁ + 2m₂N₀)/(N₂³(t₊−t₋)³), "
        "N = N₀ + N₁t + N₂t², N₂ = π: the residue matrix is a nonzero multiple of the rational matrix 2M₀N₂ − M₁N₁ + 2M₂N₀")
    for label, twoE in (("E = −2.9", sp.Rational(-29, 5)), ("E = 0", sp.Integer(0))):
        rows, okorb = [], True
        for _ in range(5):
            a1, a2, b1, b2 = planar_orbit(twoE)
            Q1 = [a1[k] + t * b1[k] for k in range(2)]
            Q2 = [a2[k] + t * b2[k] for k in range(2)]
            Np = sp.Poly(sp.expand(Q1[0] * Q2[1] - Q1[1] * Q2[0]), t, domain=sp.QQ_I)
            okorb &= Np.degree() == 2 and Np.discriminant() != 0
            Nc = [Np.coeff_monomial(t**k) for k in range(3)]
            row = []
            for a, b in ((0, 0), (0, 1), (1, 1)):
                Mp = sp.Poly(sp.expand(Q1[a] * Q1[b] + Q2[a] * Q2[b]), t, domain=sp.QQ_I)
                mc = [Mp.coeff_monomial(t**k) for k in range(3)]
                row.append(sp.expand(2 * mc[0] * Nc[2] - mc[1] * Nc[1] + 2 * mc[2] * Nc[0]))
            rows.append(row)
        rk = crank(rows)
        rep("12c " + label, okorb and rk == 3, "README claim 'the residue matrices span the symmetric 2×2 matrices': on 5 random "
            f"Gaussian-rational planar orbits on C ∩ shell (N quadratic, distinct roots) the residue matrices span a space of dimension {rk}"
            + ("" if rk == 3 else "  — THE CLAIM IS FALSE: every residue matrix vanishes (see 12d); corrected argument: 12e"))
    # 12d: the residue vanishes identically on L = 0, and there is an explicit primitive
    u1, v1, u2, v2 = sp.symbols("u1 v1 u2 v2")
    a1, a2, b1, b2 = [x1, y1], [x2, y2], [u1, v1], [u2, v2]
    wedge = lambda a, b: a[0] * b[1] - a[1] * b[0]
    Lpl = wedge(a1, b1) + wedge(a2, b2)
    v2sol = sp.solve(Lpl, v2)[0]
    onC = lambda e: sp.expand(sp.numer(sp.together(e.subs(v2, v2sol)))) == 0
    Dp = lambda F: u1 * sp.diff(F, x1) + v1 * sp.diff(F, y1) + u2 * sp.diff(F, x2) + v2 * sp.diff(F, y2)
    M0 = sp.Matrix(2, 2, lambda a, b: a1[a] * a1[b] + a2[a] * a2[b])
    DM = M0.applyfunc(Dp)
    M2 = sp.Matrix(2, 2, lambda a, b: b1[a] * b1[b] + b2[a] * b2[b])
    Nq, DN, PIp = wedge(a1, a2), Dp(wedge(a1, a2)), wedge(b1, b2)
    Rm = 2 * M0 * PIp - DM * DN + 2 * M2 * Nq
    okres = all(onC(e) for e in Rm) and not all(sp.expand(e) == 0 for e in Rm)
    okprim = all(onC(Dp(DM[a, b] / (PIp * Nq)) + 2 * M0[a, b] / Nq**2) for a in range(2) for b in range(2))
    rep("12d", okres and okprim, "identity: 2M₀N₂ − M₁N₁ + 2M₂N₀ = 2Mπ − (DM)(DN) + (D²M)N ≡ 0 modulo L (planar, symbolic; it is NOT zero off L = 0): "
        "the residues of M/N² dt vanish at both collinear points of EVERY orbit in C; explicit primitive D[−DM/(2πN)] = M/N² on C, i.e. "
        "κ₀ = −(i/4) Σ h_ab (DM)_ab/(π N) solves Dκ₀ = (i/2)Σ(I⁻¹)_ab h_ab on every orbit, for every h; κ₀ is rational in t but has a pole "
        "along π = 0 in the momenta.  The residue argument of README section 3 therefore proves nothing")
    # 12e: corrected argument — the coefficient of the double pole at N = 0
    cc, mu = sp.symbols("c mu")
    sub = {x2: cc * x1, y2: cc * y1, u1: mu * x1 - cc * u2, v1: mu * y1 - cc * v2}
    okf = sp.expand(Lpl.subs(sub)) == 0 and sp.expand(Nq.subs(sub)) == 0
    okf &= (M0.subs(sub) - (1 + cc**2) * sp.Matrix(2, 2, lambda a, b: a1[a] * a1[b])).applyfunc(sp.expand) == sp.zeros(2, 2)
    okf &= sp.expand(DN.subs(sub) - (1 + cc**2) * wedge(a1, b2)) == 0
    okf &= sp.expand(PIp.subs(sub) - mu * wedge(a1, b2)) == 0
    # κ₀ N at N = 0 equals −(i/2) tr(hM)/DN
    okf &= all(sp.simplify((DM[a, b] / (2 * PIp)).subs(sub) - (M0[a, b] / DN).subs(sub)) == 0 for a in range(2) for b in range(2))
    # {DN = 0} meets fibre ∩ shell: p2 = ν q1, p1 = (μ − cν) q1, 2T = |q1|²((μ − cν)² + ν²)
    nu = sp.Symbol("nu")
    sub2 = {u2: nu * x1, v2: nu * y1}
    T2 = sp.expand((u1**2 + v1**2 + u2**2 + v2**2).subs(sub).subs(sub2))
    okf &= sp.expand(wedge(a1, b2).subs(sub2)) == 0 and sp.expand(T2 - (x1**2 + y1**2) * ((mu - cc * nu) ** 2 + nu**2)) == 0
    rep("12e", okf, "corrected argument (replaces the residues): at a collinear configuration q2 = c·q1 the fibre of C is p1 = μq1 − c·p2, and there "
        "N = 0, M = (1+c²) q1q1ᵀ, DN = (1+c²) q1∧p2, π = μ q1∧p2.  If κ = A/N^k (A regular, A|_{N=0} ≢ 0), then Dκ = −kA·DN/N^{k+1} + … "
        "= (i/2) tr(hM)/N² forces k = 1 and A·DN = −(i/2) tr(hM) on {N = 0} ∩ C ∩ shell, i.e. A = −(i/2) h(q1,q1)/(q1∧p2) "
        "(= κ₀N there).  q1∧p2 is a non-constant linear form on the fibre whose zero set meets the shell (p2 = νq1: "
        "2T = |q1|²((μ−cν)² + ν²), any E), while h(q1,q1) does not depend on p: A is a polynomial in the momenta only if h(q1,q1) = 0.  "
        "All in-plane directions q1 occur, so h_ab = 0 for a, b ⊥ n̂: (3.1) holds, for every E")


def sec14():
    print("\n== 14. end-to-end falsification of S = F(n̂) + lower terms in the S sector (j = 0)")
    S = Six()
    t = sp.Symbol("t")
    e1 = [sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(-2, 3)]
    e2 = [sp.Rational(2, 3), sp.Rational(-2, 3), sp.Rational(1, 3)]
    n0 = cross(e1, e2)
    assert dot(e1, e1) == 1 and dot(e2, e2) == 1 and dot(e1, e2) == 0
    Fs = {"n_z": S.n[2], "n_x n_z": S.n[0] * S.n[2], "n_z²": S.n[2] ** 2}
    laps = {nm: S.lap(F) for nm, F in Fs.items()}

    def on_orbit(a1, a2, b1, b2, twoE):
        Q1 = [sp.expand((a1[0] + t * b1[0]) * e1[k] + (a1[1] + t * b1[1]) * e2[k]) for k in range(3)]
        Q2 = [sp.expand((a2[0] + t * b2[0]) * e1[k] + (a2[1] + t * b2[1]) * e2[k]) for k in range(3)]
        P1 = [b1[0] * e1[k] + b1[1] * e2[k] for k in range(3)]
        P2 = [b2[0] * e1[k] + b2[1] * e2[k] for k in range(3)]
        okorb = all(sp.simplify(x + y) == 0 for x, y in zip(cross(Q1, P1), cross(Q2, P2))) and sp.simplify(dot(P1 + P2, P1 + P2) - twoE) == 0
        Nt = sp.expand((a1[0] + t * b1[0]) * (a2[1] + t * b2[1]) - (a1[1] + t * b1[1]) * (a2[0] + t * b2[0]))
        cr = cross(Q1, Q2)
        okorb &= all(sp.expand(cr[k] - Nt * n0[k]) == 0 for k in range(3))
        sub = dict(zip(S.q, Q1 + Q2))
        sub[S.W] = Nt                                             # the branch w3 = 2N(t): n̂ = n0 constant
        Np = sp.Poly(Nt, t, domain=sp.QQ_I)
        Nc = [Np.coeff_monomial(t**k) for k in range(3)]
        ms = {}
        for nm in Fs:
            m = sp.cancel(sp.together(laps[nm].subs(sub, simultaneous=True) * Nt**2))
            okorb &= m.is_polynomial(t)
            mp = sp.Poly(m, t, domain=sp.QQ_I)
            okorb &= mp.degree() <= 2
            ms[nm] = [mp.coeff_monomial(t**k) for k in range(3)]
        return okorb and Nc[2] != 0 and Np.discriminant() != 0, Nc, ms

    for label, twoE in (("E = −2.9", sp.Rational(-29, 5)), ("E = 0", sp.Integer(0))):
        okorb, Nc, ms = on_orbit(*planar_orbit(twoE), twoE)
        rr = {nm: sp.expand(2 * mc[0] * Nc[2] - mc[1] * Nc[1] + 2 * mc[2] * Nc[0]) for nm, mc in ms.items()}
        rep("14a " + label, okorb and all(v != 0 for v in rr.values()),
            "test as requested — 'Dκ = (i/2)ΔF has a nonzero residue on an explicit planar orbit' (plane ⊥ (1,2,2)/3, L = 0 and p·p = 2E "
            "verified; ΔF computed as the 6D Laplacian, = m(t)/N(t)² on the orbit, deg m ≤ 2): residue ∝ 2m₀N₂ − m₁N₁ + 2m₂N₀ = "
            + ", ".join(f"{v} ({nm})" for nm, v in rr.items())
            + ("" if all(v != 0 for v in rr.values()) else "  — THE RESIDUES VANISH: the equation is solvable on each orbit with κ rational in t (12d); "
               "the obstruction is not a residue"))
        # corrected falsification: orbits through one collinear configuration q⁰, different momenta in fibre ∩ shell
        data = []
        okall = True
        for _ in range(3):
            a1, a2, b1, b2, be = collinear_orbit(twoE)
            ok1, Nc, ms = on_orbit(a1, a2, b1, b2, twoE)
            okall &= ok1 and Nc[0] == 0
            data.append((Nc[1], be, {nm: mc[0] for nm, mc in ms.items()}))
        g0 = data[0][2]
        okall &= all(d[2] == g0 for d in data) and all(v != 0 for v in g0.values())          # N²ΔF at q⁰: independent of p, nonzero
        okall &= all(sp.simplify(d[0] - (1 + sp.Rational(4, 9)) * 5 * d[1]) == 0 for d in data)   # DN = (1+c²)|q1| β
        okall &= len({d[0] for d in data}) == 3
        a1, a2, b1, b2, be = collinear_orbit(twoE, beta=sp.Integer(0))                           # shell point of the fibre with DN = 0
        wedge = lambda a, b: a[0] * b[1] - a[1] * b[0]
        okall &= sp.simplify(wedge(a1, b2) + wedge(b1, a2)) == 0
        rep("14b " + label, okall,
            "corrected falsification: three orbits on C ∩ shell through the same collinear configuration q⁰ (q2 = −⅔q1, |q1| = 5, plane ⊥ (1,2,2)/3): "
            "g₀ := (N²ΔF)(q⁰) = " + ", ".join(f"{sp.nsimplify(v)} ({nm})" for nm, v in g0.items())
            + " is the same nonzero number for all momenta, DN(q⁰,p) = (1+c²)|q1|β takes three different values and vanishes at an explicit point "
            "of fibre ∩ shell (β = 0).  A solution κ would need (κN)(q⁰,p) = −(i/2)g₀/DN(q⁰,p), which is not a polynomial in the momenta "
            "on fibre ∩ shell: no S = F(n̂) + lower terms exists for these F")


# ======================================================================================== section 13
def sphere_setup():
    n = list(sp.symbols("n_x n_y n_z"))
    sph = lambda e: sp.expand(sp.rem(sp.expand(e), n[2] ** 2 + n[0] ** 2 + n[1] ** 2 - 1, n[2]))
    zeta = lambda a, e: sum(cross(unit(a), n)[k] * sp.diff(e, n[k]) for k in range(3))
    return n, sph, zeta


def hab_sphere(F, Js, zeta):
    zF = [F.applyfunc(lambda e: sp.expand(zeta(a, e))) for a in range(3)]
    zz = [[zF[b].applyfunc(lambda e: sp.expand(zeta(a, e))) for b in range(3)] for a in range(3)]
    return [[((zz[a][b] + zz[b][a]) / 2 + zF[a] * Js[b] + zF[b] * Js[a]).applyfunc(sp.expand) for b in range(3)] for a in range(3)]


def Dhom(j, hb, X, w):
    """D^hom(w): h_mu(R x) = Σ_nu D_{mu nu} h_nu(x), R = 2 w wᵀ − (w·w) 1 = (w·w) × (rotation by π about w)."""
    if j == 0:
        return sp.ones(1, 1)
    ww = dot(w, w)
    Rx = [sp.expand(2 * w[k] * dot(w, X) - ww * X[k]) for k in range(3)]
    Hm = coeff_matrix(hb, X, j)
    pinv = Hm.T * (Hm * Hm.T).inv()
    hr = [sp.expand(h.subs(dict(zip(X, Rx)), simultaneous=True)) for h in hb]
    mons = [m for m in itertools.product(range(j + 1), repeat=3) if sum(m) == j]
    Cm = sp.zeros(len(hb), len(mons))
    for r, f in enumerate(hr):
        for mm, cf in sp.Poly(f, *X).terms():
            Cm[r, mons.index(mm)] = cf
    Dm = (Cm * pinv).applyfunc(sp.expand)
    assert (Dm * Hm - Cm).applyfunc(sp.expand) == sp.zeros(*Cm.shape)
    return Dm


def stereo_dim(Js, K):
    """formal power-series solutions of (3.1) at the north pole in the stereographic chart, to order K."""
    dim = Js[0].shape[0]
    xs, ys = sp.symbols("x y")
    s = xs**2 + ys**2
    nvec = [2 * xs / (1 + s), 2 * ys / (1 + s), (1 - s) / (1 + s)]
    R, x, y = ring("x y", QQ)
    A, B = [], []
    for a in range(3):
        v = cross(unit(a), nvec)
        # chart x = n_x/(1+n_z), y = n_y/(1+n_z)
        ax = sp.cancel((v[0] * (1 + nvec[2]) - nvec[0] * v[2]) / (1 + nvec[2]) ** 2)
        ay = sp.cancel((v[1] * (1 + nvec[2]) - nvec[1] * v[2]) / (1 + nvec[2]) ** 2)
        assert ax.is_polynomial(xs, ys) and ay.is_polynomial(xs, ys)
        A.append(R.from_expr(sp.expand(ax)) if ax != 0 else R.zero)
        B.append(R.from_expr(sp.expand(ay)) if ay != 0 else R.zero)
    tx = [sp.expand(sp.cancel(sp.diff(c, xs) * (1 + s) ** 2 / 2)) for c in nvec]
    ty = [sp.expand(sp.cancel(sp.diff(c, ys) * (1 + s) ** 2 / 2)) for c in nvec]
    assert sp.simplify(dot(tx, nvec)) == 0 and sp.simplify(dot(ty, nvec)) == 0
    tv = [[R.from_expr(c) if c != 0 else R.zero for c in tx], [R.from_expr(c) if c != 0 else R.zero for c in ty]]
    zeta = lambda a, f: A[a] * f.diff(x) + B[a] * f.diff(y)
    JR = [[[QQ(int(sp.Rational(Ja[m, nn]).p), int(sp.Rational(Ja[m, nn]).q)) for nn in range(dim)] for m in range(dim)] for Ja in Js]
    Jt = [[[sum((tv[i][b] * JR[b][m][nn] for b in range(3)), R.zero) for nn in range(dim)] for m in range(dim)] for i in range(2)]
    mons = [(i, d - i) for d in range(K + 1) for i in range(d + 1)]
    cols = [(mu, mon) for mu in range(dim) for mon in mons]
    rows = {}
    for mon in mons:
        g = R({mon: QQ(1)})
        z = [zeta(a, g) for a in range(3)]
        zz = [[zeta(a, z[b]) for b in range(3)] for a in range(3)]
        tau = [sum((tv[i][a] * z[a] for a in range(3)), R.zero) for i in range(2)]
        for ij, (i, jj) in enumerate(((0, 0), (0, 1), (1, 1))):
            Sij = sum((tv[i][a] * tv[jj][b] * (zz[a][b] + zz[b][a]) for a in range(3) for b in range(3)), R.zero) / 2
            for mu in range(dim):
                c = cols.index((mu, mon))
                for nu in range(dim):
                    e = tau[i] * Jt[jj][mu][nu] + tau[jj] * Jt[i][mu][nu]
                    if mu == nu:
                        e = e + Sij
                    for m2, cf in e.terms():
                        if sum(m2) <= K - 2:
                            rows.setdefault((ij, nu, m2), {})[c] = cf
    rank = dict_rank(list(rows.values()))
    return len(cols) - rank


def commutant_dim(mats):
    d = mats[0].shape[0]
    rows = []
    for Amat in mats:
        At = Amat.T
        for r in range(d):
            for c in range(d):
                row = [0] * (d * d)                   # (C At − At C)[r, c], unknown C[i, k] at index i*d + k
                for k in range(d):
                    row[r * d + k] += At[k, c]
                    row[k * d + c] -= At[r, k]
                rows.append(row)
    return d * d - qrank(rows)


def sec13():
    print("\n== 13. the system (3.1): h_ab(n̂) = 0 for a, b ⊥ n̂")
    X = list(sp.symbols("x y z"))
    n, sph, zeta = sphere_setup()
    q = list(sp.symbols("x1 y1 z1 x2 y2 z2"))
    q1, q2 = q[:3], q[3:]
    w = cross(q1, q2)
    Pn = sp.Matrix(3, 3, lambda a, b: (1 if a == b else 0) - n[a] * n[b])
    data = {}
    for j in (0, 1, 2, 3):
        hb = harmonic_basis(j, X)
        data[j] = (hb, rep_matrices(j, X, hb))
    # side remarks on h_{n.}
    Js1 = data[1][1]
    F = sp.Matrix([[n[0], n[1] * n[2], n[2] ** 2 + n[0] * n[1]]])
    h = hab_sphere(F, Js1, zeta)
    hnn = sum((n[a] * n[b] * h[a][b] for a in range(3) for b in range(3)), sp.zeros(1, 3)).applyfunc(sph)
    tvec = cross(unit(0), n)
    hnt = sum((n[a] * tvec[b] * h[a][b] for a in range(3) for b in range(3)), sp.zeros(1, 3)).applyfunc(sph)
    F0 = sp.Matrix([[n[2]]])
    h0 = hab_sphere(F0, data[0][1], zeta)
    h0nt = sph(sum(n[a] * tvec[b] * h0[a][b][0, 0] for a in range(3) for b in range(3)))
    want = sph(-sp.Rational(1, 2) * sum(cross(tvec, n)[k] * zeta(k, n[2]) for k in range(3)))
    rep("13 remark", hnn == sp.zeros(1, 3) and hnt != sp.zeros(1, 3) and h0nt != 0 and sp.expand(h0nt - want) == 0,
        "h_{n̂n̂} = Σ n_an_b h_ab = 0 for arbitrary F (generic polynomial row, j = 1), but the mixed components h_{n̂t} (t ⊥ n̂) do NOT "
        f"vanish in general: e.g. j = 0, F = n_z, t = e_x×n̂: h_{{n̂t}} = −½ζ_{{t×n̂}}F = {h0nt}.  README's 'h_{{n̂·}} = 0' should read "
        "'h_{n̂n̂} = 0' (harmless: I⁻¹ has no mixed entries on planar configurations, check 12a)")
    # (a)
    for j in (1, 2, 3):
        t0 = time.time()
        hb, Js = data[j]
        dim = 2 * j + 1
        Dn = Dhom(j, hb, X, n)                                    # = D(R_n(π)) on n·n = 1
        okinv = (Dn * Dn).applyfunc(sph) == sp.eye(dim)
        h = hab_sphere(Dn, Js, zeta)
        okh = True
        for a in range(3):
            for b in range(a, 3):
                G = sum((Pn[a, c] * Pn[b, d] * h[c][d] for c in range(3) for d in range(3)), sp.zeros(dim, dim))
                okh &= G.applyfunc(sph) == sp.zeros(dim, dim)
        # how many of the unprojected h_ab vanish? (they need not)
        Y, par = frame(j, q1, q2, X, hb)
        Dw = Dhom(j, hb, X, w)
        ww = sp.expand(dot(w, w))
        okpar = (Dw * Y - ww**j * Y * sp.diag(*par)).applyfunc(sp.expand) == sp.zeros(dim, dim)
        rep(f"13a j={j}", okinv and okh and okpar,
            f"F(n̂) = D^j(rotation by π about n̂) (matrix of x ↦ 2n̂(n̂·x) − x on the harmonic basis; F² = 1): every row satisfies "
            f"h_ab = 0 for all a, b ⊥ n̂ (P h P ≡ 0 mod n̂·n̂ = 1, P = 1 − n̂n̂ᵀ); constants satisfy it trivially; and "
            f"Σ_μ F_μ'μ(n̂(q)) Y_μi(q) = ε_i Y_μ'i(q) identically in q ∈ R^6, ε_i = parity of Y_i {par}  ({time.time() - t0:.1f}s)")
    # (b)
    for j in (0, 1, 2, 3):
        hb, Js = data[j]
        t0 = time.time()
        dims = {K: stereo_dim(Js, K) for K in ((3, 4, 5, 6) if j < 3 else (3, 4, 5, 6))}
        want = 1 if j == 0 else 2 * (2 * j + 1)
        vals = list(dims.values())
        rep(f"13b j={j}", vals[-1] == want and vals[-2] == want,
            f"independent determination: formal power-series solutions of (3.1) at a point of S² (stereographic chart, F a row of "
            f"{2 * j + 1} arbitrary Taylor polynomials of degree ≤ K, equations exact to degree K − 2): dimension {dims} "
            f"(1-jets alone: {3 * (2 * j + 1)}); README: {want}  ({time.time() - t0:.1f}s)")
    info("the system is of finite type (all second derivatives are solved for), so the stabilised dimension is the dimension of the")
    info("space of local analytic solutions; with 13a (explicit solutions c + c′·D(R_n̂(π)), 2(2j+1) of them) it is exactly that space.")
    # (c)
    for j in (0, 1, 2, 3):
        hb, Js = data[j]
        dim = 2 * j + 1
        anti = lambda A_, B_: A_ * B_ + B_ * A_
        gens = [Js[2], Js[0] * Js[0], Js[1] * Js[1], anti(Js[0], Js[1])]
        d1 = commutant_dim(gens)
        # standard spin-j matrices in the rational basis J3|m> = m|m>, J+|m> = (j−m)|m+1>, J−|m> = (j+m)|m−1>
        ms = list(range(-j, j + 1))
        J3 = sp.diag(*ms)
        Jp = sp.zeros(dim, dim)
        Jmn = sp.zeros(dim, dim)
        for k, mm in enumerate(ms):
            if mm < j:
                Jp[k + 1, k] = j - mm
            if mm > -j:
                Jmn[k - 1, k] = j + mm
        okalg = Jp * Jmn - Jmn * Jp == 2 * J3 and J3 * Jp - Jp * J3 == Jp and J3 * Jmn - Jmn * J3 == -Jmn
        okalg &= (Jp * Jmn + Jmn * Jp) / 2 + J3 * J3 == j * (j + 1) * sp.eye(dim)
        d2 = commutant_dim([J3, Jp * Jp, Jmn * Jmn, Jp * Jmn + Jmn * Jp])
        # the two solutions: 1 and D(R_z(π)); in the Cartesian model D(R_z(π)) = Dhom at w = e_z
        Dz = Dhom(j, hb, X, [0, 0, 1])
        oksol = all(Dz * G == G * Dz for G in gens) and (j == 0 or qrank([list(sp.eye(dim)), list(Dz)]) == 2)
        oksol &= all(sp.diag(*[(-1) ** abs(mm) for mm in ms]) * G == G * sp.diag(*[(-1) ** abs(mm) for mm in ms]) for G in [J3, Jp * Jp, Jmn * Jmn, Jp * Jmn + Jmn * Jp])
        want = 1 if j == 0 else 2
        rep(f"13c j={j}", d1 == want and d2 == want and okalg and oksol,
            f"Φ(g) = F(ge_z)D(g) = Σ C_μ,kl D(g)_kl: Λ_α acts on l by C ↦ C𝖩_αᵀ, right multiplication on μ by C ↦ 𝖩_αᵀC, k is a "
            f"spectator; the system Λ₃Φ = Φ𝖩₃, {{Λ_α,Λ_β}}Φ = Φ{{𝖩_α,𝖩_β}} (α,β ∈ {{1,2}}) is 'C commutes with 𝖩₃, 𝖩₁², 𝖩₂², {{𝖩₁,𝖩₂}}' "
            f"(equivalently X₃Φ = 0, (Λ±² − R±²)Φ = 0, (Λ₁²+Λ₂² − R₁² − R₂²)Φ = 0): dimension {d1} with the Cartesian 𝒥 of check 9, "
            f"{d2} with the standard spin-{j} matrices; spanned by 1 and D(R_z(π)) = (−1)^m; total 2j+1 times this = {(2 * j + 1) * d1}")


SECTIONS = {1: sec1, 2: sec2, 3: sec3, 4: sec4, 5: sec5, 6: sec6, 7: sec7, 8: sec8, 9: sec9, 10: sec10, 11: sec11, 12: sec12,
            13: sec13, 14: sec14}

if __name__ == "__main__":
    which = [int(a) for a in sys.argv[1:]] or sorted(SECTIONS)
    print("checks.py — independent verification of README.md sections 1-4  (sympy %s, exact arithmetic)" % sp.__version__)
    T0 = time.time()
    for k in which:
        t0 = time.time()
        SECTIONS[k]()
        info(f"[section {k}: {time.time() - t0:.1f}s]")
    nf = sum(1 for _, ok in RES if not ok)
    print(f"\nSUMMARY: {len(RES) - nf} PASS, {nf} FAIL" + ("" if nf == 0 else "   FAILED: " + ", ".join(t for t, ok in RES if not ok))
          + f"   (total {time.time() - T0:.0f}s)")
