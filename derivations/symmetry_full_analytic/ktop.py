"""Test of "Lemma T": the solutions of the twisted top-order equation of sector intertwiners.

  1. the planar / KS dictionary (symbolic);
  2. dim K_k(A -> B) from the twisted equation in (x, y, z), no structure assumed (ktop_eq.py);
  3. the count predicted by the planar picture, and the predicted solutions converted to sigma(x, y, z; xi) and
     verified in the equation of 2 (ktop_planar.py);
  4. the table;
  5. the degree-parity test for 1-forms.

usage: ktop.py [k3]      (k3: also the coupled k = 3 systems of part 2 that are affordable)      -> out_ktop.txt
"""
import itertools
import os
import random
import sys
import time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ktop_eq import TopSystem, X, Y, Z, XI, G  # noqa: E402
import ktop_planar as kp  # noqa: E402

OUT = open(os.path.join(HERE, "out_ktop.txt"), "w")


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + "\n")
    OUT.flush()


# ------------------------------------------------------------------------------------------------------------
def part1():
    P("== 1. planar / KS dictionary (all identities checked symbolically) ==")
    q = sp.symbols("q1x q1y q2x q2y", real=True)
    p = sp.symbols("p1x p1y p2x p2y", real=True)
    xi = sp.symbols("xi1 xi2 xi3")
    z1, z2 = q[0] + sp.I * q[1], q[2] + sp.I * q[3]
    w = [sp.expand(q[0]**2 + q[1]**2 - q[2]**2 - q[3]**2), sp.expand(2 * sp.re(sp.conjugate(z1) * z2)),
         sp.expand(2 * sp.im(sp.conjugate(z1) * z2))]
    R = sum(v**2 for v in q)
    assert sp.expand(sum(v**2 for v in w) - R**2) == 0
    Jw = sp.Matrix(3, 4, lambda i, j: sp.diff(w[i], q[j]))
    assert (Jw * Jw.T - 4 * R * sp.eye(3)).applyfunc(sp.expand) == sp.zeros(3)
    pJ = Jw.T * sp.Matrix(xi)  # p = (dw/dq)^T xi
    Jfun = lambda pp: q[0] * pp[1] - q[1] * pp[0] + q[2] * pp[3] - q[3] * pp[2]
    assert sp.expand(Jfun(pJ)) == 0
    # {J = 0} is the 3-dimensional image: p = Jw^T xi + s * (rotation direction), and J = s |q|^2
    rot = sp.Matrix([-q[1], q[0], -q[3], q[2]])
    assert (Jw * rot).applyfunc(sp.expand) == sp.zeros(3, 1) and sp.expand(Jfun(rot) - R) == 0
    assert sp.expand((pJ.T * pJ)[0] - 4 * R * sum(v**2 for v in xi)) == 0
    P("(i)   w = (|z1|^2 - |z2|^2, 2 Re conj(z1) z2, 2 Im conj(z1) z2), |w| = |q|^2;  (dw/dq)(dw/dq)^T = 4|w| 1_3;")
    P("      p = (dw/dq)^T xi_w + s (rotation vector), J = s|w|: on J = 0, xi_w = (dw/dq) p / (4|w|) is unique;  |p|^2 = 4 |w| |xi_w|^2   OK")
    # (ii)
    xi_of = (Jw * sp.Matrix(p)) / (4 * R)
    flow = lambda f: sum(p[i] * sp.diff(f, q[i]) for i in range(4))
    sub = {p[i]: pJ[i] for i in range(4)}
    x2 = sum(v**2 for v in xi)
    for a in range(3):
        assert sp.simplify(flow(w[a]).subs(sub) - 4 * R * xi[a]) == 0
        assert sp.simplify(flow(xi_of[a]).subs(sub) + 2 * x2 * w[a] / R) == 0
    P("(ii)  on J = 0:  p.grad_q w_a = 4|w| xi_a,   p.grad_q xi_a = -2 |xi|^2 w_a/|w|;  hence for mu(w, xi_w):")
    P("      p.grad_q mu = 4|w| xi.grad_w mu - 2|xi|^2 grad|w|.d_xi mu = {2|w||xi|^2, mu}_w   (1/2 |p|^2 = 2|w||xi_w|^2)   OK")
    # (iii)
    w3 = sp.Symbol("w3")
    wx = [X - Y, 2 * Z, w3]
    dw3 = {X: 2 * Y / w3, Y: 2 * X / w3, Z: -4 * Z / w3}
    xyz = (X, Y, Z)
    xi_xyz = [sum(xi[a] * (sp.diff(wx[a], v) + (dw3[v] if a == 2 else 0)) for a in range(3)) for v in xyz]
    gg = G.subs({XI[i]: xi_xyz[i] for i in range(3)}, simultaneous=True)
    d = sp.numer(sp.together(gg - 4 * (X + Y) * x2))
    assert sp.expand(sp.rem(sp.expand(d), w3**2 - 4 * (X * Y - Z**2), w3)) == 0
    qx = {X: q[0]**2 + q[1]**2, Y: q[2]**2 + q[3]**2, Z: q[0] * q[2] + q[1] * q[3]}
    assert sp.expand(w[0] - (X - Y).subs(qx)) == 0 and sp.expand(w[1] - (2 * Z).subs(qx)) == 0
    assert sp.expand(w[2]**2 - (4 * (X * Y - Z**2)).subs(qx)) == 0
    P("(iii) w = (x - y, 2z, w3), w3 = 2 Im conj(z1) z2 = +-2 sqrt(xy - z^2), |w| = x + y;  xi_(x,y,z) = (dw/d(x,y,z))^T xi_w:")
    P("      xi_x = xi1 + (2y/w3) xi3, xi_y = -xi1 + (2x/w3) xi3, xi_z = 2 xi2 - (4z/w3) xi3;")
    P("      g(xi, xi) = 4 (x + y) |xi_w|^2 = 4 |w| |xi_w|^2 = |p|^2   (constant 4)   OK")
    # (iv)
    zb1, zb2 = sp.conjugate(z1), sp.conjugate(z2)
    th = pJ[0] - sp.I * pJ[1]
    assert sp.expand(th - 2 * (xi[0] * zb1 + (xi[1] + sp.I * xi[2]) * zb2)) == 0
    P1 = pJ[0] + sp.I * pJ[1]
    th2 = pJ[2] - sp.I * pJ[3]
    pi0, pi1 = sp.symbols("pi0 pi1")
    cone = {xi[0]: pi0**2 - pi1**2, xi[1]: sp.I * (pi0**2 + pi1**2), xi[2]: 2 * pi0 * pi1}
    assert sp.expand(x2.subs(cone)) == 0
    Lf = (pi0 - pi1) * zb1 + sp.I * (pi0 + pi1) * zb2
    Lpf = (pi0 + pi1) * z1 + sp.I * (pi0 - pi1) * z2
    assert sp.expand(th.subs(cone) - 2 * (pi0 + pi1) * Lf) == 0
    assert sp.expand(th2.subs(cone) - 2 * sp.I * (pi0 - pi1) * Lf) == 0
    assert sp.expand(P1.subs(cone) - 2 * (pi0 - pi1) * Lpf) == 0
    assert sp.expand((sum(xi[a] * w[a] for a in range(3))).subs(cone) - Lf * Lpf) == 0
    disc = sp.discriminant(sp.expand(th.subs(cone)).subs(pi1, 1), pi0)
    assert sp.simplify(disc) != 0
    P("(iv)  theta = conj(p_1c) = p1x - i p1y = 2 [xi1 conj(z1) + (xi2 + i xi3) conj(z2)] on J = 0 (weight -1, linear in xi_w).")
    P("      On the null cone xi = (pi0^2 - pi1^2, i(pi0^2 + pi1^2), 2 pi0 pi1):")
    P("          theta       = 2 (pi0 + pi1) * L,     L  = (pi0 - pi1) conj(z1) + i (pi0 + pi1) conj(z2)   (weight -1)")
    P("          conj(p_2c)  = 2i (pi0 - pi1) * L,    p_1c = 2 (pi0 - pi1) * L',  L' = (pi0 + pi1) z1 + i (pi0 - pi1) z2")
    P("          L * L' = xi_w . w = q.p/2  (the dilation)")
    P("      theta is NOT a perfect square in (pi0 : pi1): discriminant =", sp.factor(disc), "!= 0.  It is a product of a")
    P("      CONSTANT spinor (pi0 + pi1) and the q-dependent spinor L; the weight -1 object on the cone is L alone.")
    P("")


# ------------------------------------------------------------------------------------------------------------
PAIRS = [("S", "S"), ("S", "Po"), ("S", "Pe"), ("Po", "Po"), ("Pe", "Pe"), ("Po", "Pe"), ("Pe", "Po"), ("S", "De"), ("S", "Do")]
# truncation degrees: (first D shown, D used for the bound); the bound at any D is valid, it decreases to the truth
DS = {0: (1, 3), 1: (5, 7), 2: (9, 10)}
DS_FLAT3 = (8, 9)
DS3 = {("S", "Po"): 14, ("Po", "Pe"): 14}


def part2(do_k3):
    P("== 2. dim K_k(A -> B) from the twisted equation, no structure assumed ==")
    P("equation (derived by composing symbols, ktop_eq.py):  -1/2 {g, sigma} + C_B(xi) sigma - sigma C_A(xi) == 0 mod g(xi, xi);")
    P("reduced sigma (degree <= 1 in xi_x), power series at (x, y, z) = (2, 3, 1) to degree D, all Taylor equations of")
    P("degree <= D - 1; integer matrix M.  'jets' = dimension of the 2k-jets that extend = #low - (rank M - rank M_high),")
    P("high = unknowns of degree > 2k.  M_high has full column rank in every run (mod p, hence over Q), so")
    P("dim K_k <= nullity_Q(M) <= nullity_p(M) = jets (finite type: a solution with zero 2k-jet is zero).")
    P("p = 2147483629; 'exactQ' = the same two ranks over Q (fmpz_mat.rank) for the small systems.")
    res = {}
    for k in (0, 1, 2, 3):
        for A, B in PAIRS:
            flat = (A, B) in (("S", "S"), ("S", "Pe"), ("Pe", "Pe"))
            if k < 3:
                Dl = DS[k]
            elif flat:
                Dl = DS_FLAT3
            elif do_k3 and (A, B) in DS3:
                Dl = (DS3[(A, B)],)
            else:
                continue
            for D in Dl:
                t = time.time()
                s = TopSystem(A, B, k, D)
                lo, hi, rk, rh = s.count(2 * k)
                jets = lo - (rk - rh)
                ex = ""
                if s.ncols <= 700:
                    lo2, hi2, rk2, rh2 = s.count(2 * k, p=0)
                    assert (rk2, rh2) == (rk, rh)
                    ex = " exactQ"
                assert rh == hi, "high block not of full column rank"
                P(f"  {A:>2}->{B:<2} k={k} D={D:2d}  {len(s.rows):5d} x {s.ncols:5d}  rank {rk:5d}  high {hi:5d} (full)  "
                  f"nullity = jets = {jets:4d}{ex}  [{time.time()-t:.0f}s]")
                assert jets == s.ncols - rk
                res[(A, B, k)] = (jets, D, bool(ex))
    P("")
    return res


# ------------------------------------------------------------------------------------------------------------
def part3(rng, kmax_family, do_k3):
    P("== 3. the predicted count ==")
    P("Rational conventions (ktop_planar.py): a_i = z_i, b_i = conj z_i independent; xi.dw = c1 dw1 + cp d(w2 + i w3) + cm d(w2 - i w3);")
    P("cone c1 = A B, cp = A^2/2, cm = -B^2/2;  theta/2 = B L, L = A b1 - B b2;  p_1c/2 = A L', L' = B a1 + A a2;  L L' = xi.w;")
    P("flat CKTs of rank n on the cone = Sym^{2n} of the twistor coordinates (A, B, Om1 = B w1 + A w+, Om2 = A w1 - B w-).")
    a1, a2, b1, b2, A, B = kp.a1, kp.a2, kp.b1, kp.b2, kp.A, kp.B
    c1, cp, cm = A * B, A**2 / 2, -B**2 / 2
    assert sp.expand(c1 * b1 + 2 * cm * b2 - B * kp.L) == 0 and sp.expand(-c1 * b2 + 2 * cp * b1 - A * kp.L) == 0
    assert sp.expand(c1 * a1 + 2 * cp * a2 - A * kp.LP) == 0 and sp.expand(-c1 * a2 + 2 * cm * a1 + B * kp.LP) == 0
    assert sp.expand(kp.L * kp.LP - (c1 * kp.W1 + cp * kp.WP + cm * kp.WM)) == 0
    assert sp.expand(A * kp.OM1 + B * kp.OM2 - 2 * kp.L * kp.LP) == 0
    w1s, wps, wms = sp.symbols("w1 wp wm")  # flat transport on the cone: xi^# = (c1, 2cm, 2cp) in (w1, w+, w-)
    for Om in (B * w1s + A * wps, A * w1s - B * wms):
        assert sp.expand(c1 * sp.diff(Om, w1s) + 2 * cm * sp.diff(Om, wps) + 2 * cp * sp.diff(Om, wms)) == 0
    assert sp.expand(c1**2 + 4 * cp * cm) == 0
    P("   identities for theta, p_1c, L L' = xi.w, A Om1 + B Om2 = 2 xi.w, transport of Om1, Om2: OK")
    P("")
    P("d_k(m) := dim {flat polynomial CKTs of rank k + m divisible by theta^m on the cone}:")
    P("   upper bound: exact rank (over Q) of the vanishing conditions (order m at B = 0 and at L = 0) at random integer points;")
    P("   lower bound: the family mu = B^m (A Om1 + B Om2)^m nu = (theta/2)^m L'^m 2^m nu, nu in Sym^{2k-m}: C(2k - m + 3, 3).")
    P("   k  m  brute  C(2k-m+3,3)")
    for k in range(4):
        for m in range(0, 5):
            if k + m > 5:
                continue
            db, df = kp.d_brute(k, m, rng), kp.d_formula(k, m)
            P(f"   {k}  {m}  {db:5d}  {df:5d}  {'OK' if db == df else 'MISMATCH'}")
            assert db == df
    P("   => divisibility by theta^m forces divisibility by B^m (constant spinor) and by (xi.w)^m = (L L')^m (the quadric")
    P("      A Om1 + B Om2 = 0 is irreducible and contains the zeros of L and of L'); hence")
    P("      K_k^planar(weight m > 0) = L'^m * Sym^{2k-m}(A, B, Om1, Om2),  weight -m: L^m * Sym^{2k-m};  zero for m > 2k.")
    P("")
    P("Assembly.  Weights about the normal: S {0}, Po {+1, -1}, Pe {0}, De {+2, 0, -2}, Do {+1, -1}; frames (rows = weights):")
    P("   Po: [[z1, z2], [conj z1, conj z2]];  Pe: [i w3];  De: [[z1^2, z1 z2, z2^2], [x, z, y], [conj...]];  Do: i w3 * (Po frame).")
    P("   K_k(A -> B) = sum over ALL pairs (m', m) of K_k^planar(weight m' - m):  dim = sum_{m', m} C(2k - |m' - m| + 3, 3).")
    P("   NO reflection constraint for local solutions: the in-plane flip maps w3 -> -w3, i.e. the germ at a generic point to a")
    P("   germ at another point (it relates the (m', m) and (-m', -m) entries of a GLOBAL solution, it does not cut the local space).")
    P("")
    P("Predicted solutions converted to sigma(x, y, z, om = i w3; xi) and tested in the equation of part 2:")
    P("   sigma = Y_B^{-1} lambda Y_A in the section z1 = 1 (weight 0: independent of the section), lambda lifted from the cone.")
    P("   'symbolic': E[sigma] == 0 mod g and mod om^2 = 4(z^2 - xy), exactly; 'points': E = 0 exactly at 3 rational points x")
    P("   (2k+4) rational null covectors each; rank = exact rank of the values of the family at random rational points (a lower bound")
    P("   for the dimension of its span).")
    fam = {}
    for k in range(4):
        for Asec, Bsec in PAIRS:
            if k > kmax_family and not (do_k3 and (Asec, Bsec) in DS3):
                continue
            t = time.time()
            tot, ok, rk, mode, sols = kp.check_family(Asec, Bsec, k, rng, symbolic=(k <= 1))
            fam[(Asec, Bsec, k)] = (tot, ok, rk, mode)
            P(f"  {Asec:>2}->{Bsec:<2} k={k}  predicted {tot:4d}  solve the equation: {ok:4d}  rank {rk:4d}  ({mode})  [{time.time()-t:.0f}s]")
            assert ok == tot == rk
            if (Asec, Bsec, k) in (("S", "Pe", 0), ("Po", "Po", 0), ("S", "Po", 1), ("S", "De", 0)):
                for s in sorted(sols, key=lambda m: len(str(m)))[:2]:
                    P("        sigma =", s.tolist())
    P("")
    return fam


# ------------------------------------------------------------------------------------------------------------
def part4(res, fam):
    P("== 4. table: dim K_k(A -> B), equation (part 2) vs prediction (part 3) ==")
    P("   eq = upper bound over Q from the equation (truncation degree D in brackets; * = also exact ranks over Q);")
    P("   pred = sum_{m',m} C(2k-|m'-m|+3, 3);  fam = verified explicit solutions, rank (lower bound; s = symbolic, p = points).")
    P(f"   {'pair':8s}" + "".join(f"| k={k}: eq      pred  fam    " for k in range(4)))
    bad = []
    for Asec, Bsec in PAIRS:
        line = f"   {Asec:>2}->{Bsec:<4s}"
        for k in range(4):
            pred = kp.predicted(Asec, Bsec, k)[0]
            if (Asec, Bsec, k) in res:
                j, D, ex = res[(Asec, Bsec, k)]
                e = f"{j:4d}[{D:2d}]{'*' if ex else ' '}"
                if j != pred:
                    bad.append((Asec, Bsec, k, j, pred))
            else:
                e = "   -     "
            f = fam.get((Asec, Bsec, k))
            fs = f"{f[2]:4d}{f[3][0]}" if f else "   - "
            line += f"|    {e} {pred:4d} {fs}   "
        P(line)
    P("   mismatches (eq != pred):", bad if bad else "none")
    P("")


# ------------------------------------------------------------------------------------------------------------
def part5(rng):
    P("== 5. the 1-form (degree-parity) test ==")
    r1, r2, r12, rho, w3 = gens = sp.symbols("r1 r2 r12 rho w3", positive=True)
    X1, X2, X3 = r1**2, r2**2, r12**2
    w3sq = 4 * X1 * X2 - (X1 + X2 - X3)**2
    rels = [(rho, rho**2 - X1 - X2), (w3, w3**2 - w3sq)]
    # d/dX_i for functions of the five generators (X = (r1^2, r2^2, r12^2))
    dW = [(4 * X2 - 2 * (X1 + X2 - X3)), (4 * X1 - 2 * (X1 + X2 - X3)), 2 * (X1 + X2 - X3)]

    def dX(f, i):
        e = sp.diff(f, w3) * dW[i] / (2 * w3)
        if i == 0:
            e += sp.diff(f, r1) / (2 * r1) + sp.diff(f, rho) / (2 * rho)
        elif i == 1:
            e += sp.diff(f, r2) / (2 * r2) + sp.diff(f, rho) / (2 * rho)
        else:
            e += sp.diff(f, r12) / (2 * r12)
        return e

    def zero(e):
        num = sp.expand(sp.numer(sp.together(e)))
        for g_, rel in rels:
            num = sp.rem(num, rel, g_)
        return sp.expand(num) == 0

    def proj(f, odd):
        """character component: odd in the generators of `odd`, even in the others"""
        tot = 0
        for signs in itertools.product((1, -1), repeat=5):
            ch = 1
            for g_, s_ in zip(gens, signs):
                if g_ in odd:
                    ch *= s_
            tot += ch * f.subs({g_: s_ * g_ for g_, s_ in zip(gens, signs)}, simultaneous=True)
        return tot / 32

    def degree(f):
        t = sp.Symbol("t", positive=True)
        sc = {r1: t * r1, r2: t * r2, r12: t * r12, rho: t * rho, w3: t**2 * w3}
        return sp.simplify(t * sp.diff(sp.log(f.subs(sc, simultaneous=True)), t)).subs(t, 1)

    P("F = C(r1, r2, r12, rho, w3) over K0 = C(r1^2, r2^2, r12^2): Galois group (Z_2)^5 (x, y, x+y-2z, x+y, xy-z^2: no product")
    P("of a nonempty subset is a square).  A homogeneous element of the character odd in the set S is (prod_S s) * h, h in K0")
    P("homogeneous, deg h even; deg(prod_S s) = #(S & {r1, r2, r12, rho}) + 2 [w3 in S].  So deg == #(S & {r1,r2,r12,rho}) mod 2.")
    # monomial check of the degree rule
    for S in itertools.chain.from_iterable(itertools.combinations(gens, n) for n in range(6)):
        mono = sp.prod(S) if S else sp.Integer(1)
        assert (degree(mono) - len([s for s in S if s != w3])) % 2 == 0
    P("   degree rule on the 32 character monomials: OK")
    ex = {
        "log r1": sp.log(r1),
        "log(r1 + r2)": sp.log(r1 + r2),
        "log(rho + r1)": sp.log(rho + r1),
        "log(r1 + r2 + r12)": sp.log(r1 + r2 + r12),
        "r1/rho": r1 / rho,
        "r1 r2/(rho r12)": r1 * r2 / (rho * r12),
        "log((r1^2+r2^2-r12^2 + i w3)/(2 r1 r2))  [i * angle]": sp.log((X1 + X2 - X3 + sp.I * w3) / (2 * r1 * r2)),
        "log(r1 w3 + r2 r12 rho)/... - 3 log r2": sp.log(r1 * w3 + r2 * r12 * rho) - 3 * sp.log(r2),
        "log(r1 + rho) log-free combination r1 w3/(rho^3 + r12^3)": r1 * w3 / (rho**3 + r12**3),
        "(r1 + 2 r2 - r12)/(rho + 3 r1)": (r1 + 2 * r2 - r12) / (rho + 3 * r1),
        "log(r1^3 + r2 r12 rho + r2 w3)": sp.log(r1**3 + r2 * r12 * rho + r2 * w3),
        "r1 r12/w3": r1 * r12 / w3,
    }
    for _ in range(4):  # random homogeneous ratios and logs
        def hom(d):
            ms = [m for m in itertools.product(range(d + 1), repeat=5) if m[0] + m[1] + m[2] + m[3] + 2 * m[4] == d]
            return sum(rng.randint(-3, 3) * sp.prod([g_**e for g_, e in zip(gens, m)]) for m in rng.sample(ms, 3)) + r1**d
        d = rng.randint(1, 3)
        ex[f"random: ratio of homogeneous degree {d}"] = hom(d) / hom(d)
        ex[f"random: log of homogeneous degree {d}"] = sp.log(hom(d))
    P("   c (degree 0 up to a log)                                         chi_{r1}  chi_{r1,w3}   [control: chi_{r1,rho}, chi_{r1,r2}]")
    for name, c in ex.items():
        co = [dX(c, i) for i in range(3)]
        z1 = all(zero(proj(f, {r1})) for f in co)
        z2 = all(zero(proj(f, {r1, w3})) for f in co)
        c1 = all(zero(proj(f, {r1, rho})) for f in co)
        c2 = all(zero(proj(f, {r1, r2})) for f in co)
        P(f"   {name[:66]:66s} {'0' if z1 else 'NONZERO':8s}  {'0' if z2 else 'NONZERO':8s}      [{'0' if c1 else 'nonzero'}, {'0' if c2 else 'nonzero'}]")
        assert z1 and z2
    P("   attempted counterexamples (each violates a hypothesis):")
    for name, c in {"c = r1 (degree 1, not 0)": r1, "c = log(1 + r1) (dc not homogeneous)": sp.log(1 + r1),
                    "c = r1/r2^2 (degree -1)": r1 / r2**2}.items():
        co = [dX(c, i) for i in range(3)]
        P(f"   {name:66s} chi_{{r1}} component {'0' if all(zero(proj(f, {r1})) for f in co) else 'NONZERO'}")
    P("   On R^6 with K0 replaced by C(q) the rule FAILS (C(q) has homogeneous elements of odd degree): c = q_1x/r1 has degree 0")
    P("   and is odd in r1 only.  The test is valid for functions on triangle space (coefficients over C(r1^2, r2^2, r12^2)) only.")
    P("   Result: no counterexample within the hypotheses; the parity argument is correct as stated (it is the observation that")
    P("   an element odd in r1 only is r1 h or r1 w3 h with h in K0 of even degree, so its degree is odd, never -2).")
    P("")


if __name__ == "__main__":
    rng = random.Random(20261206)
    t0 = time.time()
    part1()
    res = part2("k3" in sys.argv)
    fam = part3(rng, 2, "k3" in sys.argv)
    part4(res, fam)
    part5(random.Random(1))  # own seed: independent of the other parts
    P(f"total time {time.time()-t0:.0f}s")
