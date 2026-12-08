"""Independent audit checks for README section 3 (Theorem 2).  Written from the README text only;
does not import checks.py or anything from codex/.   ~/.venvs/sao/bin/python audit_checks.py [T1 T2 ...]

T1  frames j = 1, 2, 3: invertible at a generic point; zeta_a Y = J_a Y with constant J_a, [J_a, J_b] = J_{a x b}
T2  Delta F + 2 grad F . grad Y Y^-1 = sum I^-1_ab h_ab   (3D, exact at a rational point, j = 1 frame, generic F)
    and on a planar configuration = sum_{a,b in plane} M_ab h_ab / N^2, h_nn = 0
T3  planar identities: momenta with L = 0, D N at collinear q, D[-DM/(2 pi N)] = M/N^2 on C, Coulomb primitive
T4  in-plane rotations of p1 and of v generate a 4-dimensional Lie algebra, rank 3 on the planar shell
T5  local-ring obstruction, finite test: kappa = b/N^k (b polynomial) with D kappa = (h(q1,q1)+h(q2,q2))/N^2
    on C n shell forces h = 0   (ranks mod p at random F_p-points of C n shell; E = 1 and E = 0)
T6  system (3.1): formal power series solution space, j = 0..3 (exact over Q); the solution D(R_n(pi));
    commutant of J3, J1^2, J2^2, {J1, J2}, j = 0..8
"""
import sys
import itertools
import random
import sympy as sp
from flint import fmpq_mat, fmpq, nmod_mat

R = sp.Rational
todo = set(sys.argv[1:])
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name} {extra}")
    sys.stdout.flush()


def want(t):
    return not todo or t in todo


a1, a2, a3, b1, b2, b3 = sp.symbols("a1 a2 a3 b1 b2 b3")
q1 = sp.Matrix([a1, a2, a3])
q2 = sp.Matrix([b1, b2, b3])
QV = [a1, a2, a3, b1, b2, b3]
E3 = [sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])]


W = sp.Symbol("W")          # W = |q1 x q2|, kept symbolic; dW/dv = N.dN/dv / W
_Nv = q1.cross(q2)
_dW = {v: sum(_Nv[k] * sp.diff(_Nv[k], v) for k in range(3)) / W for v in QV}


def dq(f, v):
    return sp.diff(f, v) + sp.diff(f, W) * _dW[v]


def zeta(a, f):
    """rotation field about the constant axis a, acting on functions of (q1, q2) (and of W)"""
    v1, v2 = a.cross(q1), a.cross(q2)
    return sum(v1[k] * dq(f, q1[k]) + v2[k] * dq(f, q2[k]) for k in range(3))


def harmonic_basis(j):
    """rational basis of harmonic polynomials of degree j in X"""
    X = sp.symbols("X1 X2 X3")
    mons = [X[0]**i * X[1]**k * X[2]**(j - i - k) for i in range(j + 1) for k in range(j + 1 - i)]
    cs = sp.symbols(f"c0:{len(mons)}")
    P = sum(c * m for c, m in zip(cs, mons))
    lap = sp.expand(sum(sp.diff(P, x, 2) for x in X))
    eqs = sp.Poly(lap, *X).coeffs() if lap != 0 else []
    sol = sp.solve(eqs, cs, dict=True)[0] if eqs else {}
    P = P.subs(sol)
    free = [c for c in cs if c not in sol]
    return X, [sp.expand(P.subs({c: (1 if c == f else 0) for c in free})) for f in free]


def rep_matrices(j):
    """J_a with zeta_a B = J_a B on harmonic polynomials B_mu(X) of degree j (exact, rational)"""
    X, B = harmonic_basis(j)
    Xv = sp.Matrix(X)
    Js = []
    for a in E3:
        v = a.cross(Xv)
        rows = []
        for Bm in B:
            img = sp.expand(sum(v[k] * sp.diff(Bm, X[k]) for k in range(3)))
            cs = sp.symbols(f"d0:{len(B)}")
            eq = sp.Poly(img - sum(c * Bn for c, Bn in zip(cs, B)), *X).coeffs()
            s = sp.solve(eq, cs, dict=True)[0]
            rows.append([s.get(c, 0) for c in cs])
        Js.append(sp.Matrix(rows))
    return X, B, Js


def polar(B, X, vecs):
    """full polarisation of the homogeneous polynomial B at the list of vectors"""
    ts = sp.symbols(f"t0:{len(vecs)}")
    arg = sum((t * v for t, v in zip(ts, vecs)), sp.zeros(3, 1))
    e = sp.expand(B.subs({X[k]: arg[k] for k in range(3)}, simultaneous=True))
    return sp.Poly(e, *ts).coeff_monomial(sp.prod(ts))


def frame(j):
    """Y_{mu i}: natural covariants B_mu(q1^a q2^(j-a)), unnatural B_mu(q1^a q2^(j-1-a) N), N = q1 x q2"""
    X, B, Js = rep_matrices(j)
    Nv = q1.cross(q2)
    cols = [[q1] * a + [q2] * (j - a) for a in range(j, -1, -1)]
    cols += [[q1] * a + [q2] * (j - 1 - a) + [Nv] for a in range(j - 1, -1, -1)]
    Y = sp.Matrix(len(B), len(cols), lambda m, i: polar(B[m], X, cols[i]))
    return Y, Js


PT = {a1: 1, a2: 2, a3: 2, b1: 2, b2: 1, b3: -2}  # |q1 x q2| = 9

if want("T1"):
    print("T1 frames")
    for j in (1, 2, 3):
        Y, Js = frame(j)
        d = Y.subs(PT).det()
        report(f"j={j}: {Y.shape[0]}x{Y.shape[1]} frame invertible at the test point", d != 0, f"det = {d}")
        ok = all((Y.applyfunc(lambda e, a=a: zeta(a, e)) - Js[k] * Y).applyfunc(sp.expand) == sp.zeros(*Y.shape)
                 for k, a in enumerate(E3))
        report(f"j={j}: zeta_a Y = J_a Y with the constant matrices of the harmonic representation", ok)
        ok = all(Js[k] * Js[l] - Js[l] * Js[k] == sum((E3[k].cross(E3[l])[m] * Js[m] for m in range(3)), sp.zeros(*Js[0].shape))
                 for k in range(3) for l in range(3))
        report(f"j={j}: [J_a, J_b] = J_(a x b)", ok)
        lapY = Y.applyfunc(lambda e: sp.expand(sum(sp.diff(e, v, 2) for v in QV)))
        report(f"j={j}: Delta_6 Y = 0 (so c0 = 0)", lapY == sp.zeros(*Y.shape))
        degs = [sp.Poly(Y[0, i] if Y[0, i] != 0 else Y[1, i], *QV).total_degree() for i in range(Y.shape[1])]
        report(f"j={j}: degrees of the covariants per column", True, str(degs))


def h_tensor(Frow, Js, pt=None):
    """h_ab = 1/2 (zeta_a zeta_b + zeta_b zeta_a) F + (zeta_a F) J_b + (zeta_b F) J_a   (rows)"""
    zF = [Frow.applyfunc(lambda e, a=a: zeta(a, e)) for a in E3]
    zzF = [[zF[b].applyfunc(lambda e, a=a: zeta(a, e)) for b in range(3)] for a, _ in zip(E3, range(3))]
    h = [[(zzF[a][b] + zzF[b][a]) / 2 + zF[a] * Js[b] + zF[b] * Js[a] for b in range(3)] for a in range(3)]
    if pt is not None:
        h = [[h[a][b].subs(pt) for b in range(3)] for a in range(3)]
    return h


if want("T2"):
    print("T2 degree -2 right-hand side")
    Y, Js = frame(1)
    Nv = q1.cross(q2)
    n = Nv / W
    Frow = sp.Matrix([[n[0] * n[2] + 3 * n[1], n[1]**2 - n[0], n[2]**3 + n[0] * n[1]]])
    grad = lambda f: sp.Matrix([dq(f, v) for v in QV])
    lap = lambda f: sum(dq(dq(f, v), v) for v in QV)
    PT3 = dict(PT)
    PT3[W] = 9
    for label, pt in (("generic 3D point", PT3), ("planar point (n = e_z)", {a1: 3, a2: 1, a3: 0, b1: -1, b2: 2, b3: 0, W: 7})):
        Yp = Y.subs(pt)
        Yinv = Yp.inv()
        lhs = sp.zeros(1, 3)
        gF = [grad(Frow[m]).subs(pt) for m in range(3)]
        gY = [[grad(Y[m, i]).subs(pt) for i in range(3)] for m in range(3)]
        for nu in range(3):
            lhs[nu] = lap(Frow[nu]).subs(pt) + 2 * sum(gF[m].dot(gY[m][i]) * Yinv[i, nu] for m in range(3) for i in range(3))
        q1p, q2p = q1.subs(pt), q2.subs(pt)
        I = (q1p.dot(q1p) + q2p.dot(q2p)) * sp.eye(3) - q1p * q1p.T - q2p * q2p.T
        Iinv = I.inv()
        h = h_tensor(Frow, Js, pt)
        rhs = sum((Iinv[a, b] * h[a][b] for a in range(3) for b in range(3)), sp.zeros(1, 3))
        report(f"{label}: Delta F + 2 grad F.grad Y Y^-1 = sum I^-1_ab h_ab", (lhs - rhs) == sp.zeros(1, 3), f"value {list(lhs)}")
        if pt is not PT3:
            M = q1p * q1p.T + q2p * q2p.T
            Nn = q1p[0] * q2p[1] - q1p[1] * q2p[0]
            pl = sum((M[a, b] * h[a][b] for a in range(2) for b in range(2)), sp.zeros(1, 3)) / Nn**2
            report("planar: = sum_{a,b in plane} M_ab h_ab / N^2", (lhs - pl) == sp.zeros(1, 3))
            report("planar: h_nn = 0", h[2][2] == sp.zeros(1, 3))
            report("planar: h_ab is not zero for this F (the test is not vacuous)",
                   any(h[a][b] != sp.zeros(1, 3) for a in range(2) for b in range(2)))

# ---------------------------------------------------------------- planar objects
x1, y1, x2, y2, u1, v1, u2, v2 = sp.symbols("x1 y1 x2 y2 u1 v1 u2 v2")
Q1, Q2, P1, P2 = sp.Matrix([x1, y1]), sp.Matrix([x2, y2]), sp.Matrix([u1, v1]), sp.Matrix([u2, v2])
wedge = lambda a, b: a[0] * b[1] - a[1] * b[0]
PLQ, PLP = [x1, y1, x2, y2], [u1, v1, u2, v2]


def Dflow(f):
    return sum(pp * sp.diff(f, qq) for qq, pp in zip(PLQ, PLP))


if want("T3"):
    print("T3 planar identities")
    e1, e2, e3 = sp.symbols("e1 e2 e3")
    onC = {u1: 2 * e1 * x1 + e3 * x2, v1: 2 * e1 * y1 + e3 * y2, u2: 2 * e2 * x2 + e3 * x1, v2: 2 * e2 * y2 + e3 * y1}
    Lpl = wedge(Q1, P1) + wedge(Q2, P2)
    report("p = eta_x grad x + eta_y grad y + eta_z grad z has L = 0 (3 parameters = all of Pi_q)", sp.expand(Lpl.subs(onC)) == 0)
    Npl = wedge(Q1, Q2)
    pi = wedge(P1, P2)
    report("D^2 N = 2 pi", sp.expand(Dflow(Dflow(Npl)) - 2 * pi) == 0)
    M = Q1 * Q1.T + Q2 * Q2.T
    prim = -M.applyfunc(Dflow) / (2 * pi * Npl)
    res = (prim.applyfunc(Dflow) - M / Npl**2).subs(onC).applyfunc(sp.factor)
    report("D[-DM/(2 pi N)] = M/N^2 on L = 0 (a primitive rational in p exists: residue tests are empty)", res == sp.zeros(2, 2))
    res_off = sp.simplify((prim.applyfunc(Dflow) - M / Npl**2)[0, 0].subs({x1: 1, y1: 2, x2: 3, y2: -1, u1: 1, v1: 1, u2: 2, v2: 5}))
    report("... and it fails off L = 0 (control)", res_off != 0, f"residual {res_off}")
    X_, Y_, c, s, uu, vv, zz = sp.symbols("X_ Y_ c s uu vv zz")
    col = {x1: X_ * c, y1: X_ * s, x2: Y_ * c, y2: Y_ * s,
           u1: uu * c - Y_ * zz * s, v1: uu * s + Y_ * zz * c, u2: vv * c + X_ * zz * s, v2: vv * s - X_ * zz * c}
    red = lambda e: sp.expand(sp.expand(e.subs(col)).subs(s**2, 1 - c**2))
    report("collinear q = (X e, Y e): p1 = u e + Y z e', p2 = v e - X z e' solve L = 0", red(Lpl) == 0)
    report("D N = -(X^2 + Y^2) z there", sp.expand(red(Dflow(Npl)) + (X_**2 + Y_**2) * zz) == 0)
    report("2T = u^2 + v^2 + (X^2 + Y^2) z^2 there (rank 3)", sp.expand(red(P1.dot(P1) + P2.dot(P2)) - (uu**2 + vv**2 + (X_**2 + Y_**2) * zz**2)) == 0)
    # planar Coulomb primitive  D[(q1^u)/(l r1)] = -(q1.u)/r1^3,  u constant
    c1, c2 = sp.symbols("c1 c2")
    U = sp.Matrix([c1, c2])
    r1 = sp.sqrt(Q1.dot(Q1))
    ell = wedge(Q1, P1)
    res = sp.simplify(Dflow(wedge(Q1, U) / (ell * r1)) + Q1.dot(U) / r1**3)
    report("D[(q1^u)/(l r1)] = -(q1.u)/r1^3 (Coulomb primitive, pole at l = q1^p1 = 0)", res == 0)
    # the three shears are tangent to {q : L(q,p) = 0} and span it (3D check at a point of C)
    p1v, p2v = sp.Matrix([1, 2, 0]), sp.Matrix([3, -1, 0])
    sh = [list(2 * p1v) + [0, 0, 0], [0, 0, 0] + list(2 * p2v), list(p2v) + list(p1v)]
    Lmat = sp.Matrix([[sp.diff((q1.cross(p1v) + q2.cross(p2v))[k], v) for v in QV] for k in range(3)])
    report("shears along (2p1,0), (0,2p2), (p2,p1): in ker dL(.,p), rank 3 = dim ker (pi != 0)",
           all(Lmat * sp.Matrix(sv) == sp.zeros(3, 1) for sv in sh) and sp.Matrix(sh).rank() == 3 and Lmat.rank() == 3)

if want("T4"):
    print("T4 in-plane rotations")
    J = sp.Matrix([[0, -1], [1, 0]])
    Z2 = sp.zeros(2, 2)
    A = sp.Matrix(sp.BlockMatrix([[J, Z2], [Z2, Z2]]))            # rotate p1, p2 fixed
    Bm = sp.Matrix(sp.BlockMatrix([[J, -J], [-J, J]])) / 2          # rotate v = p1 - p2, P = p1 + p2 fixed
    gens = [A, Bm]
    span = sp.Matrix([list(g) for g in gens])
    while True:
        new = [g * h - h * g for g in gens for h in gens]
        cand = gens[:]
        for m in new:
            if sp.Matrix([list(g) for g in cand] + [list(m)]).rank() > len(cand):
                cand.append(m)
        if len(cand) == len(gens):
            break
        gens = cand
    report("generated Lie algebra has dimension 4 (gl(2) = u(2)_C inside so(4))", len(gens) == 4, f"dim {len(gens)}")
    report("all generators antisymmetric (preserve p1^2 + p2^2)", all(g + g.T == sp.zeros(4, 4) for g in gens))
    for Ev, pv in ((R(15), sp.Matrix([1, 2, 3, 1])), (0, sp.Matrix([1, 2, 2 * sp.I, sp.I]))):
        rk = sp.Matrix([list(g * pv) for g in gens]).rank()
        report(f"orbit through p = {list(pv)} (p.p = {sp.expand(pv.dot(pv))}) has dimension 3 = dim of the planar shell", rk == 3)

if want("T5"):
    print("T5 local-ring obstruction (finite test, mod p)")
    PR = 65521
    rng = random.Random(7)

    def points(Eval, npts):
        pts = []
        while len(pts) < npts:
            q = [rng.randrange(1, PR) for _ in range(4)]
            pu1, pv1, pu2 = (rng.randrange(1, PR) for _ in range(3))
            # L = x1 v1 - y1 u1 + x2 v2 - y2 u2 = 0  ->  v2
            pv2 = (q[3] * pu2 - (q[0] * pv1 - q[1] * pu1)) * pow(q[2], -1, PR) % PR
            p = [pu1, pv1, pu2, pv2]
            T2 = sum(t * t for t in p) % PR
            if Eval == 0:
                # null total momentum: rescale p2 by s with p1^2 + s^2 p2^2 = 0, keeping L = 0 by rescaling q2 by 1/s
                a_, b_ = (p[0]**2 + p[1]**2) % PR, (p[2]**2 + p[3]**2) % PR
                if a_ == 0 or b_ == 0:
                    continue
                t = (-a_ * pow(b_, -1, PR)) % PR
                sq = pow(t, (PR + 1) // 4, PR)
                if sq * sq % PR != t:
                    continue
                p[2], p[3] = p[2] * sq % PR, p[3] * sq % PR
                isq = pow(sq, -1, PR)
                q[2], q[3] = q[2] * isq % PR, q[3] * isq % PR
            else:
                if T2 == 0:
                    continue
                t = 2 * Eval * pow(T2, -1, PR) % PR
                sq = pow(t, (PR + 1) // 4, PR)
                if sq * sq % PR != t:
                    continue
                p = [c * sq % PR for c in p]
            assert (q[0] * p[1] - q[1] * p[0] + q[2] * p[3] - q[3] * p[2]) % PR == 0
            assert (sum(c * c for c in p) - 2 * Eval) % PR == 0
            pts.append((q, p))
        return pts

    def mons(nv, degs):
        return [m for d in degs for m in itertools.product(range(d + 1), repeat=nv) if sum(m) == d]

    def ev(m, vals):
        r = 1
        for e, v in zip(m, vals):
            if e:
                r = r * pow(v, e, PR) % PR
        return r

    def test(Eval, k, n):
        qm, pm = mons(4, [2 * k - 1]), mons(4, range(n + 1))
        ncol = len(qm) * len(pm)
        pts = points(Eval, ncol + 60)
        A = nmod_mat(len(pts), ncol + 3, PR)
        Z = nmod_mat(len(pts), ncol, PR)
        for r, (q, p) in enumerate(pts):
            Nn = (q[0] * q[3] - q[1] * q[2]) % PR
            DN = (p[0] * q[3] + q[0] * p[3] - p[1] * q[2] - q[1] * p[2]) % PR
            pe = [ev(m, p) for m in pm]
            col = 0
            for m in qm:
                bq = ev(m, q)
                # D(q^m) = sum_i m_i p_i q^(m - e_i)
                dq = 0
                for i in range(4):
                    if m[i]:
                        mm = list(m)
                        mm[i] -= 1
                        dq = (dq + m[i] * p[i] * ev(mm, q)) % PR
                base = (Nn * dq - k * bq * DN) % PR
                for pv in pe:
                    A[r, col] = base * pv % PR
                    Z[r, col] = bq * pv % PR
                    col += 1
            Nk = pow(Nn, k - 1, PR)
            # G0 = h11 (x1^2 + x2^2) + 2 h12 (x1 y1 + x2 y2) + h22 (y1^2 + y2^2)
            A[r, ncol] = (-Nk * (q[0]**2 + q[2]**2)) % PR
            A[r, ncol + 1] = (-Nk * 2 * (q[0] * q[1] + q[2] * q[3])) % PR
            A[r, ncol + 2] = (-Nk * (q[1]**2 + q[3]**2)) % PR
        rk_full = A.rank()
        Ab = nmod_mat(len(pts), ncol, PR)
        for r in range(len(pts)):
            for c_ in range(ncol):
                Ab[r, c_] = A[r, c_]
        rk_b = Ab.rank()
        rk_z = Z.rank()
        # every solution has h = 0  <=>  the 3 h-columns are independent modulo the b-columns
        # kernel of the b-part should be exactly the b vanishing on C n shell (no D-invariant b/N^k)
        okh = rk_full == rk_b + 3
        okk = (ncol - rk_b) == (ncol - rk_z)
        report(f"E={Eval} k={k} p-degree<={n}: {ncol} unknowns; h forced to 0: rank {rk_full} = {rk_b} + 3;"
               f" solutions with h = 0: {ncol - rk_b} = {ncol - rk_z} (b = 0 on C n shell)", okh and okk)

    for Eval in (1, 0):
        for k, n in ((1, 5), (2, 4), (3, 3)):
            test(Eval, k, n)

if want("T6"):
    print("T6 system (3.1)")
    u, v = sp.symbols("u v")
    # gnomonic chart n ~ (u, v, 1); rotation fields on functions of (u, v)
    zf = [(-u * v, -(1 + v**2)), (1 + u**2, u * v), (-v, u)]
    Zf = lambda a, f: zf[a][0] * sp.diff(f, u) + zf[a][1] * sp.diff(f, v)
    tang = [(1, 0, -u), (0, 1, -v)]

    def h31(F, Js):
        """the three rows h(t_i, t_j), t_i tangent at n ~ (u, v, 1), for a row F(u, v)"""
        zF = [F.applyfunc(lambda e, a=a: Zf(a, e)) for a in range(3)]
        zzF = [[zF[b].applyfunc(lambda e, a=a: Zf(a, e)) for b in range(3)] for a in range(3)]
        h = [[(zzF[a][b] + zzF[b][a]) / 2 + zF[a] * Js[b] + zF[b] * Js[a] for b in range(3)] for a in range(3)]
        out = []
        for i, j_ in ((0, 0), (0, 1), (1, 1)):
            out.append(sum((tang[i][a] * tang[j_][b] * h[a][b] for a in range(3) for b in range(3)), sp.zeros(1, F.shape[1])))
        return out

    for j in range(0, 4):
        X, B, Js = rep_matrices(j)
        dim = 2 * j + 1
        K = 7 if j < 3 else 6
        mon = [(i, k) for d in range(K + 1) for i in range(d + 1) for k in [d - i]]
        idx = {(nu, m): c for c, (nu, m) in enumerate(itertools.product(range(dim), mon))}
        # equations are linear in F: apply h31 to each basis monomial u^i v^k e_nu
        rows = {}
        for (nu, m), c in idx.items():
            F = sp.zeros(1, dim)
            F[nu] = u**m[0] * v**m[1]
            for ie, hrow in enumerate(h31(F, Js)):
                for comp in range(dim):
                    e = sp.expand(hrow[comp])
                    if e == 0:
                        continue
                    for (du, dv), cf in sp.Poly(e, u, v).terms():
                        if du + dv <= K - 2:   # safe Taylor degrees
                            rows.setdefault((ie, comp, du, dv), {})[c] = cf
        Mq = fmpq_mat(len(rows), len(idx))
        for r, row in enumerate(rows.values()):
            for c, cf in row.items():
                Mq[r, c] = fmpq(int(sp.numer(cf)), int(sp.denom(cf)))
        low = [c for (nu, m), c in idx.items() if sum(m) <= 1]
        high = [c for (nu, m), c in idx.items() if sum(m) > 1]
        Mh = fmpq_mat(len(rows), len(high))
        for r in range(len(rows)):
            for cc, c in enumerate(high):
                Mh[r, cc] = Mq[r, c]
        proj = len(low) - Mq.rank() + Mh.rank()   # dimension of the 1-jets that extend to degree K
        expect = 1 if j == 0 else 2 * dim
        # jets of degree <= 4 for comparison
        low4 = [c for (nu, m), c in idx.items() if sum(m) <= 4]
        high4 = [c for (nu, m), c in idx.items() if sum(m) > 4]
        Mh4 = fmpq_mat(len(rows), len(high4))
        for r in range(len(rows)):
            for cc, c in enumerate(high4):
                Mh4[r, cc] = Mq[r, c]
        proj4 = len(low4) - Mq.rank() + Mh4.rank()
        report(f"j={j}: power-series solutions of (3.1) to degree {K}: 1-jets extending = {proj}, 4-jets extending = {proj4}"
               f" (expected {expect}; exact ranks over Q)", proj == expect and proj4 == expect)
        if j >= 1:
            # the second family: F = c' D(R_n(pi)),  B(R X) = D(R) B(X),  R X = 2 n (n.X) - X
            nn = sp.Matrix([u, v, 1]) / sp.sqrt(1 + u**2 + v**2)
            Xv = sp.Matrix(X)
            RX = 2 * nn * (nn.dot(Xv)) - Xv
            Dm = sp.zeros(dim, dim)
            for mrow in range(dim):
                img = sp.expand(B[mrow].subs({X[k]: RX[k] for k in range(3)}, simultaneous=True))
                cs = sp.symbols(f"g0:{dim}")
                eq = sp.Poly(sp.expand(img - sum(c * Bn for c, Bn in zip(cs, B))), *X).coeffs()
                sol = sp.solve(eq, cs, dict=True)[0]
                for ncol_ in range(dim):
                    Dm[mrow, ncol_] = sp.simplify(sol.get(cs[ncol_], 0))
            okD = True
            for mrow in range(dim):
                for hrow in h31(Dm[mrow, :], Js):
                    okD &= all(sp.simplify(e) == 0 for e in hrow)
            report(f"j={j}: every row of D(R_n(pi)) solves (3.1); constants do trivially", okD)
            # a wrong sign convention would not: replace J by -J
            bad = any(sp.simplify(e) != 0 for hrow in h31(Dm[0, :], [-Jm for Jm in Js]) for e in hrow)
            report(f"j={j}: control, with J -> -J the row D(R_n(pi)) is not a solution", bad)
    for j in range(0, 9):
        # commutant of J3, J1^2, J2^2, {J1, J2} in the weight basis (J_+^2, J_-^2, J3): diagonal with c_(m+2) = c_m
        dim = 2 * j + 1
        ms = list(range(-j, j + 1))
        Jp = sp.zeros(dim, dim)
        for i, m in enumerate(ms[:-1]):
            Jp[i + 1, i] = sp.sqrt(j * (j + 1) - m * (m + 1))
        Jm_ = Jp.T
        J3 = sp.diag(*ms)
        Jx, Jy = (Jp + Jm_) / 2, (Jp - Jm_) / (2 * sp.I)
        gens = [J3, Jx * Jx, Jy * Jy, Jx * Jy + Jy * Jx]
        Xs = sp.symbols(f"m0:{dim*dim}")
        Xm = sp.Matrix(dim, dim, Xs)
        eqs = []
        for g in gens:
            eqs += list((Xm * g - g * Xm).applyfunc(sp.expand))
        Asys = sp.Matrix([[sp.diff(e, xx) for xx in Xs] for e in eqs if e != 0]) if any(e != 0 for e in eqs) else sp.zeros(1, dim * dim)
        cdim = dim * dim - Asys.rank()
        report(f"j={j}: commutant dimension {cdim}", cdim == (1 if j == 0 else 2))

print("ALL PASS" if ok_all else "SOME FAILED")
