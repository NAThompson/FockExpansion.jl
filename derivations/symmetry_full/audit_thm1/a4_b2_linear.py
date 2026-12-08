"""Audit of Theorem 1, Step B2, by exact linear algebra mod a prime (own test; uses only the explicit formula verified in a2).

Candidates: f(p, L) = sum c_{alpha,beta} p^alpha L^beta, |alpha| <= DP, |beta| <= DL (all monomials; not assumed invariant).
TEST  (what regularity of s1 gives):  N_f := (q1 x u).l1 = 0 on Z_n = {|l1|^2 = 0, T = E}, u = df/dp1 at fixed L, L = L(q,p);
                                      pair: (q x om).(q x v) = 0 on Z_p = {|q x v|^2 = 0, T = E}.
CONCLUSION claimed by B2:             p1 x u = 0 on M_E x C^3 (L independent of p); pair: v x om = 0.
Each sampled point gives a linear equation on c. nullity(TEST) is an upper bound (mod-p rank <= rank) for the number of
candidates passing; B2 holds on this candidate space iff null(TEST) is contained in null(CONCLUSION), i.e.
nullity(TEST) == nullity(TEST + CONCLUSION).  Predicted: both couplings -> C[L] + (T - E) C[p, L]."""
import numpy as np, itertools, sys, math
P = 998244353                      # prime, = 1 mod 4
rng = np.random.default_rng(20261206)
def inv(a): return pow(int(a) % P, P - 2, P)
def sqrt_mod(a):
    a %= P
    if a == 0: return 0
    if pow(a, (P - 1) // 2, P) != 1: return None
    # Tonelli-Shanks
    qq, s = P - 1, 0
    while qq % 2 == 0: qq //= 2; s += 1
    z = 2
    while pow(z, (P - 1) // 2, P) != P - 1: z += 1
    m, c, t, r = s, pow(z, qq, P), pow(a, qq, P), pow(a, (qq + 1) // 2, P)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % P; i += 1
        b = pow(c, 1 << (m - i - 1), P); m, c, t, r = i, b * b % P, t * b * b % P, r * b % P
    return r
def cross(a, b): return [(a[1]*b[2] - a[2]*b[1]) % P, (a[2]*b[0] - a[0]*b[2]) % P, (a[0]*b[1] - a[1]*b[0]) % P]
def dot(a, b): return sum(x * y for x, y in zip(a, b)) % P
def rnd(n=3): return [int(x) for x in rng.integers(1, P, n)]
def nullity(rows, ncols):
    M = np.array(rows, dtype=np.int64) % P
    r = 0; nr = M.shape[0]
    for c in range(ncols):
        piv = None
        for i in range(r, nr):
            if M[i, c]: piv = i; break
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = M[r] * inv(M[r, c]) % P
        nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]
        if len(nz): M[nz] = (M[nz] - np.outer(M[nz, c], M[r])) % P
        r += 1
        if r == nr: break
    return ncols - r

def monos(nv, deg): return [a for a in itertools.product(range(deg + 1), repeat=nv) if sum(a) <= deg]
def powtab(vals, deg):
    return [[pow(v, e, P) for e in range(deg + 1)] for v in vals]
def setup(DP, DL):
    return monos(6, DP), monos(3, DL)
def grad_rows(p, L, MA, MB, DP, DL):
    """for every monomial: (d/dp_j p^alpha) L^beta, j = 0..5 -> array [6, ncols]"""
    tp = powtab(p, DP); tl = powtab(L, DL)
    lb = [tl[0][b[0]] * tl[1][b[1]] % P * tl[2][b[2]] % P for b in MB]
    out = np.zeros((6, len(MA) * len(MB)), dtype=np.int64)
    for ia, al in enumerate(MA):
        for j in range(6):
            if al[j] == 0: continue
            g = al[j]
            for k2 in range(6):
                g = g * tp[k2][al[k2] - (1 if k2 == j else 0)] % P
            for ib in range(len(MB)):
                out[j, ia * len(MB) + ib] = g * lb[ib] % P
    return out
def shell_p(E2, first=None):
    """random p with p.p = E2 (= 2E); `first` = prescribed p1"""
    while True:
        p1 = first if first is not None else rnd()
        x, y = rnd(2)
        z = sqrt_mod(E2 - dot(p1, p1) - x * x - y * y)
        if z is not None: return list(p1), [x, y, z if rng.integers(2) else (P - z) % P]
def null_vec(qv):
    """isotropic n orthogonal to qv (both choices at random)"""
    while True:
        w = rnd(); e1 = cross(qv, w); e2 = cross(qv, e1)
        s = sqrt_mod(-dot(e2, e2) * inv(dot(e1, e1)))
        if s is None: return None
        if rng.integers(2): s = (P - s) % P
        n = [(s * a + b) % P for a, b in zip(e1, e2)]
        assert dot(n, n) == 0 and dot(n, qv) == 0
        return n
def Lof(q1, q2, p1, p2): return [(a + b) % P for a, b in zip(cross(q1, p1), cross(q2, p2))]
def vec(c, g):  # sum_j c_j * g[j]
    return (sum(int(c[j]) * g[j] for j in range(len(c)))) % P

def eq_nuc_test(E2, MA, MB, DP, DL):
    while True:
        q1 = rnd(); n = null_vec(q1)
        if n is not None: break
    al, be = rnd(2); p1 = [(al * a + be * b) % P for a, b in zip(q1, n)]
    p1, p2 = shell_p(E2, p1); q2 = rnd()
    l1 = cross(q1, p1); assert dot(l1, l1) == 0 and (dot(p1, p1) + dot(p2, p2) - E2) % P == 0
    G = grad_rows(p1 + p2, Lof(q1, q2, p1, p2), MA, MB, DP, DL)
    c = cross(l1, q1)                       # (q1 x u).l1 = u.(l1 x q1)
    return [vec(c, G[:3])]
def eq_nuc_concl(E2, MA, MB, DP, DL):
    p1, p2 = shell_p(E2); G = grad_rows(p1 + p2, rnd(), MA, MB, DP, DL)
    rows = []
    for k in range(3):                      # (p1 x u)_k
        e = [0, 0, 0]; e[k] = 1; c = cross(e, p1); rows.append(vec(c, G[:3]))
    return rows
def eq_pair_test(E2, MA, MB, DP, DL):
    i2 = inv(2)
    while True:
        q = rnd(); n = null_vec(q)
        if n is None: continue
        al, be = rnd(2); v = [(al * a + be * b) % P for a, b in zip(q, n)]
        x, y = rnd(2); z = sqrt_mod(2 * E2 - dot(v, v) - x * x - y * y)      # |P|^2 + |v|^2 = 2 (a + b) = 4E
        if z is not None: break
    Pc = [x, y, z]; p1 = [(a + b) * i2 % P for a, b in zip(Pc, v)]; p2 = [(a - b) * i2 % P for a, b in zip(Pc, v)]
    q2 = rnd(); q1 = [(a + b) % P for a, b in zip(q, q2)]
    qv = cross(q, v); assert dot(qv, qv) == 0 and (dot(p1, p1) + dot(p2, p2) - E2) % P == 0
    G = grad_rows(p1 + p2, Lof(q1, q2, p1, p2), MA, MB, DP, DL)
    c = cross(qv, q)                        # (q x om).(q x v) = om.((q x v) x q)
    return [(vec(c, G[:3]) - vec(c, G[3:])) % P]
def eq_pair_concl(E2, MA, MB, DP, DL):
    p1, p2 = shell_p(E2); G = grad_rows(p1 + p2, rnd(), MA, MB, DP, DL)
    v = [(a - b) % P for a, b in zip(p1, p2)]; rows = []
    for k in range(3):
        e = [0, 0, 0]; e[k] = 1; c = cross(e, v); rows.append((vec(c, G[:3]) - vec(c, G[3:])) % P)
    return rows
def eq_const(E2, MA, MB, DP, DL):
    """f = P(L) on M_E x C^3:  all p-derivatives tangent to M_E vanish:  (p_i d_j - p_j d_i) f = 0"""
    p1, p2 = shell_p(E2); p = p1 + p2; G = grad_rows(p, rnd(), MA, MB, DP, DL); rows = []
    for i in range(6):
        for j in range(i + 1, 6):
            rows.append((p[i] * G[j] - p[j] * G[i]) % P)
    return rows
def collect(fn, npts, *a):
    rows = []
    for _ in range(npts): rows += fn(*a)
    return rows
def nmon(nv, d): return math.comb(nv + d, nv) if d >= 0 else 0

if __name__ == '__main__':
    cases = [(2, 2), (3, 1), (3, 2), (4, 1)] if len(sys.argv) < 2 else [tuple(map(int, s.split(','))) for s in sys.argv[1:]]
    print(f'prime {P}; every nullity is an upper bound for the true dimension; predictions are exhibited subspaces (lower bounds)')
    for DP, DL in cases:
        MA, MB = setup(DP, DL); nc = len(MA) * len(MB); nL = len(MB)
        for E2, lab in [(7, 'E = 7/2'), (0, 'E = 0')]:
            args = (E2, MA, MB, DP, DL); npt = nc + 60
            An = collect(eq_nuc_test, npt, *args); Ap = collect(eq_pair_test, npt, *args)
            Cn = collect(eq_nuc_concl, npt // 3 + 20, *args); Cp = collect(eq_pair_concl, npt // 3 + 20, *args)
            Cc = collect(eq_const, npt // 4 + 20, *args)                      # rank 5 per point
            pred_both = nL * (1 + nmon(6, DP - 2))                              # C[L] + (T - E) C[p,L]
            pred_nuc = nL * (nmon(3, DP) + nmon(6, DP - 2))                    # C[p2, L] + (T - E) C[p, L]
            r = dict(nuc_test=nullity(An, nc), nuc_concl=nullity(Cn, nc), nuc_both=nullity(An + Cn, nc),
                     pair_test=nullity(Ap, nc), pair_concl=nullity(Cp, nc), pair_both=nullity(Ap + Cp, nc),
                     np_test=nullity(An + Ap, nc), const=nullity(Cc, nc), np_const=nullity(An + Ap + Cc, nc))
            print(f'deg_p <= {DP}, deg_L <= {DL}, {lab}: {nc} candidates')
            print(f'   nuclear : pass test {r["nuc_test"]}, satisfy p1 x u = 0: {r["nuc_concl"]}, both {r["nuc_both"]}; predicted {pred_nuc}'
                  f'  -> B2 nuclear {"OK" if r["nuc_test"] == r["nuc_both"] == r["nuc_concl"] else "FAILS"}')
            print(f'   pair    : pass test {r["pair_test"]}, satisfy v x om = 0: {r["pair_concl"]}, both {r["pair_both"]}; predicted {pred_nuc}'
                  f'  -> B2 pair {"OK" if r["pair_test"] == r["pair_both"] == r["pair_concl"] else "FAILS"}')
            print(f'   nuclear + pair tests: {r["np_test"]};  f = P(L) on M_E: {r["const"]};  all together {r["np_const"]}; predicted {pred_both}'
                  f'  -> {"only P(L) mod (T - E)" if r["np_test"] == r["np_const"] == pred_both else "MISMATCH"}')
            sys.stdout.flush()
