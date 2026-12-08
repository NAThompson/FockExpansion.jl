"""Ball-arithmetic certificate (python-flint, acb.integral: rigorous enclosures) of the two rank statements.

A. Full problem: at one rational point (p, L) of the shell T = E (E != 0, and a second point with E = 0), the
   kicks K = d_q I_v of five orbits of the leaf {p, L fixed}, with one coordinate dropped, have a 5x5 determinant
   whose enclosure excludes 0.  Hence the kicks span p^perp there (they always satisfy K.p = 0).
B. S sector: on C = {L = 0} (plane z = 0) the in-plane kicks of three orbits have rank 3, and the normal-normal
   Hessians (H11, H12, H22) of three orbits have nonzero 3x3 determinant.
The contour is an ellipse around the two roots of Q1; any closed contour gives a rigorous period of the same
analytic integrand, so only closedness matters: r1 = sqrt(a) e sinh(mu + i theta) is exact on the ellipse and
r12 = sqrt(A) prod_s sqrt(c - s) sqrt((t - s)/(c - s)) over the two roots s of Q12 (principal branches, analytic on the contour).
Run: ~/.venvs/sao/bin/python certify.py -> out_certify.txt
"""
import sys
import cmath
import sympy as sp
from flint import acb, acb_mat, ctx, fmpq
from periods import J, dq, ARGS

ctx.prec = 200
plain = lambda e: sp.lambdify(ARGS, e, modules=[{}], cse=True)
dJ = [plain(dq(J, i)) for i in range(6)]
ddJ = [plain(dq(dq(J, 2 + 3 * j), 2 + 3 * k)) for j, k in [(0, 0), (0, 1), (1, 1)]]


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), acb(0))


def period(funcs, q, p):
    q = [acb(x) for x in q]
    p = [acb(x) for x in p]
    q1, q2, p1, p2 = q[:3], q[3:], p[:3], p[3:]
    a, B, r2 = dot(p1, p1), dot(q1, p1), dot(q1, q1)
    c = -B / a
    e = ((B * B - a * r2).sqrt()) / a  # half the root separation of Q1
    d = [x - y for x, y in zip(q1, q2)]
    v = [x - y for x, y in zip(p1, p2)]
    A, Bv, d2 = dot(v, v), dot(d, v), dot(d, d)
    disc = (Bv * Bv - A * d2).sqrt()
    s = [(-Bv + disc) / A, (-Bv - disc) / A]  # roots of Q12
    # ellipse parameter: half the elliptic "radius" of the nearer root of Q12 (floating point; any mu is rigorous
    # as long as acb.integral succeeds, since the integrand is then analytic on the contour and the contour closed)
    mus = [abs(cmath.acosh(complex((x - c) / e)).real) for x in s]
    mu = acb(fmpq(int(min(mus) * 500), 1000))
    sA = A.sqrt()
    sa = a.sqrt()
    rt = [(c - x).sqrt() for x in s]
    out = []
    for f in funcs:
        def g(th, analytic, f=f):
            z = mu + acb(0, 1) * th
            ch, sh = z.cosh(), z.sinh()
            t = c + e * ch
            r1 = sa * e * sh
            # (t - s)/(c - s) never meets the negative real axis on a convex contour around c that excludes s
            r12 = sA * rt[0] * rt[1] * ((t - s[0]) / (c - s[0])).sqrt(analytic=analytic) * ((t - s[1]) / (c - s[1])).sqrt(analytic=analytic)
            args = [x + t * y for x, y in zip(q, p)] + p + [r1, r12]
            return f(*args) * e * sh * acb(0, 1)
        out.append(acb.integral(g, 0, 2 * acb.pi(), rel_tol=2.0**-60, abs_tol=2.0**-60, eval_limit=10**6))
    return out


def leaf(q0, p, al, be, ga):
    p1, p2 = p[:3], p[3:]
    return [q0[i] + al * p1[i] + ga * p2[i] for i in range(3)] + [q0[3 + i] + ga * p1[i] + be * p2[i] for i in range(3)]


def show(x):
    return x.str(12)


def main(out):
    Q = fmpq
    print("== A. kicks span p^perp ==", file=out)
    cases = {
        "E != 0 (real rational p)": ([Q(1), Q(1, 2), Q(-1, 3), Q(2, 5), Q(-1), Q(3, 4)], None),
        # null p: p1 = (3, 4, 0), p2 = (1+2i, 2-i, 5i): a = 25, b = (1+2i)^2 + (2-i)^2 - 25 = -25, a + b = 0
        "E = 0 (null p)": ([acb(3), acb(4), acb(0), acb(1, 2), acb(2, -1), acb(0, 5)], None),
    }
    for name, (p, _) in cases.items():
        p = [acb(x) for x in p]
        print(f"  [{name}]  2T = {show(dot(p, p))}", file=out)
        q0 = [acb(Q(1, 3)), acb(Q(-2, 5)), acb(Q(1, 2), Q(1, 7)), acb(Q(3, 4)), acb(Q(1, 5), Q(-1, 3)), acb(Q(-1, 2))]
        params = [(Q(1, 10), Q(-1, 5), Q(1, 7)), (Q(-1, 3), Q(1, 4), Q(-1, 9)), (Q(1, 6), Q(2, 5), Q(1, 3)),
                  (Q(-1, 4), Q(-1, 7), Q(2, 9)), (Q(2, 7), Q(1, 9), Q(-1, 4))]
        rows = []
        for al, be, ga in params:
            q = leaf(q0, p, acb(al), acb(be), acb(ga, 1) / 3)
            K = period(dJ, q, p)
            print(f"    K.p = {show(dot(K, p))}", file=out)
            rows.append(K)
        for drop in (5, 0):
            M = acb_mat([[r[j] for j in range(6) if j != drop] for r in rows])
            det = M.det()
            scale = 1
            for r in rows:
                scale *= max(abs(complex(x)) for x in r)
            print(f"    det (coordinate {drop} dropped) = {show(det)};  det/prod(row norms) ~ {abs(complex(det)) / scale:.2e};"
                  f"  contains 0: {det.contains(0)}", file=out)

    print("\n== B. S sector, plane z = 0 ==", file=out)
    p = [acb(Q(1)), acb(Q(1, 2)), acb(0), acb(Q(-2, 3)), acb(Q(3, 4)), acb(0)]
    zero = [acb(0)] * 6
    params = [(Q(1, 2), Q(-1, 3), Q(1, 5)), (Q(-1, 4), Q(2, 3), Q(1, 6)), (Q(2, 5), Q(1, 7), Q(-1, 3))]
    Ks, Hs = [], []
    for al, be, ga in params:
        q = leaf(zero, p, acb(al, Q(1, 3)), acb(be), acb(ga, Q(1, 4)))
        K = period(dJ, q, p)
        Ks.append(K)
        Hs.append(period(ddJ, q, p))
        print(f"    K_z components: {show(K[2])}, {show(K[5])}", file=out)
    for cols in ([0, 1, 3], [1, 3, 4]):
        det = acb_mat([[r[j] for j in cols] for r in Ks]).det()
        print(f"    in-plane kicks, columns {cols}: det = {show(det)}; contains 0: {det.contains(0)}", file=out)
    det = acb_mat(Hs).det()
    print(f"    Hessians (H11, H12, H22) of three orbits: det = {show(det)}; contains 0: {det.contains(0)}", file=out)


if __name__ == "__main__":
    with open("out_certify.txt", "w") as fh:
        class Tee:
            def write(self, s):
                sys.stdout.write(s)
                fh.write(s)
                fh.flush()

            def flush(self):
                sys.stdout.flush()
        main(Tee())
