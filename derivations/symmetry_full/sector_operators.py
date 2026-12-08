"""Sector operators of H = -1/2 Delta_6 + V - E on R^6 = (q1, q2), in x = r1^2, y = r2^2, z = q1.q2.

Derivation.  For T(q1, q2) harmonic on R^6 and f = f(x, y, z):
    Delta_6 (T f) = T Delta_6 f + 2 grad T . grad f,   grad_1 f = 2 q1 f_x + q2 f_z,  grad_2 f = 2 q2 f_y + q1 f_z,
so  grad T . grad f = 2 f_x (q1.d1)T + f_z (q2.d1)T + 2 f_y (q2.d2)T + f_z (q1.d2)T,  and the polarisation
operators q_a.d_b map the tensor basis of a sector into itself.  With
    H_S f = -1/2 [4x f_xx + 4y f_yy + (x+y) f_zz + 4z f_xz + 4z f_yz + 6 f_x + 6 f_y] + (V - E) f
this gives H(sum_k T_k f_k) = sum_k T_k (H_sec f)_k,  H_sec = H_S 1 + C_sec, C_sec constant-coefficient first order.

Verification: an operator of order 2 is determined by its action on polynomials of degree <= 2, so
    Delta_6 (T_k m) = sum_j T_j (Lap_sec)_{jk} m   for every monomial m = x^a y^b z^c, a+b+c <= 3,
checked as an identity of polynomials in the six Cartesian coordinates, is a proof (V - E is a multiplication).
"""
import itertools
import sympy as sp

q1 = sp.Matrix(sp.symbols("a1:4"))
q2 = sp.Matrix(sp.symbols("b1:4"))
X, Y, Z = sp.symbols("x y z")
xq, yq, zq = q1.dot(q1), q2.dot(q2), q1.dot(q2)
N = q1.cross(q2)


def st(a, b):
    """symmetric traceless part of a (x) b"""
    M = (a * b.T + b * a.T) / 2
    return M - sp.eye(3) * M.trace() / 3


def lap6(F):
    return sum(sp.diff(F, v, 2) for v in list(q1) + list(q2))


def LapS(f):
    d = sp.diff
    return (4 * X * d(f, X, 2) + 4 * Y * d(f, Y, 2) + (X + Y) * d(f, Z, 2) + 4 * Z * d(f, X, Z) + 4 * Z * d(f, Y, Z)
            + 6 * d(f, X) + 6 * d(f, Y))


# H_sec = H_S 1 + C,  C[j][k] = {derivative variable: coefficient}  (acts on component k, lands in component j)
SECTORS = {
    "S": dict(basis=[sp.Matrix([1])], C=[[{}]]),
    "Po": dict(basis=[q1, q2], C=[[{X: -2}, {Z: -1}], [{Z: -1}, {Y: -2}]]),
    "Pe": dict(basis=[N], C=[[{X: -2, Y: -2}]]),
    "De": dict(basis=[st(q1, q1), st(q1, q2), st(q2, q2)],
               C=[[{X: -4}, {Z: -1}, {}], [{Z: -2}, {X: -2, Y: -2}, {Z: -2}], [{}, {Z: -1}, {Y: -4}]]),
    "Do": dict(basis=[st(q1, N), st(q2, N)], C=[[{X: -4, Y: -2}, {Z: -1}], [{Z: -1}, {X: -2, Y: -4}]]),
}


def Hsec_kinetic(name, comps):
    """kinetic part of H_sec applied to a list of component functions of (x, y, z)"""
    C = SECTORS[name]["C"]
    out = []
    for j in range(len(comps)):
        e = -sp.Rational(1, 2) * LapS(comps[j])
        for k in range(len(comps)):
            for v, c in C[j][k].items():
                e += c * sp.diff(comps[k], v)
        out.append(sp.expand(e))
    return out


if __name__ == "__main__":
    toq = {X: xq, Y: yq, Z: zq}
    mons = [X**a * Y**b * Z**c for a, b, c in itertools.product(range(4), repeat=3) if a + b + c <= 3]
    print("coordinates x = r1^2, y = r2^2, z = q1.q2;  V = -Z1/sqrt(x) - Z2/sqrt(y) + lam/sqrt(x + y - 2z)")
    print("H_S f = -1/2 [4x f_xx + 4y f_yy + (x+y) f_zz + 4z f_xz + 4z f_yz + 6 f_x + 6 f_y] + (V - E) f\n")
    names = {"S": ["f"], "Po": ["f", "g"], "Pe": ["h"], "De": ["f1", "f2", "f3"], "Do": ["g1", "g2"]}
    btxt = {"S": "psi = f", "Po": "psi = q1 f + q2 g", "Pe": "psi = (q1 x q2) h",
            "De": "psi = {q1 q1} f1 + {q1 q2} f2 + {q2 q2} f3", "Do": "psi = {q1 N} g1 + {q2 N} g2, N = q1 x q2"}
    for name, sec in SECTORS.items():
        basis = sec["basis"]
        n = len(basis)
        for T in basis:  # harmonic basis tensors
            assert all(sp.expand(lap6(e)) == 0 for e in T)
        nchk = 0
        for k in range(n):
            for m in mons:
                comps = [m if j == k else sp.Integer(0) for j in range(n)]
                lhs = (-sp.Rational(1, 2) * (basis[k] * m.subs(toq)).applyfunc(lap6)).applyfunc(sp.expand)
                res = Hsec_kinetic(name, comps)
                rhs = sp.zeros(*basis[0].shape)
                for j in range(n):
                    rhs += basis[j] * res[j].subs(toq)
                assert (lhs - rhs).applyfunc(sp.expand) == sp.zeros(*basis[0].shape), (name, k, m)
                nchk += 1
        print(f"{name}:  {btxt[name]}")
        for j in range(n):
            s = f"H_S {names[name][j]}"
            for k in range(n):
                for v, c in sec["C"][j][k].items():
                    s += f" {'-' if c < 0 else '+'} {abs(c) if abs(c) != 1 else ''}{' ' if abs(c) != 1 else ''}{names[name][k]}_{v}"
            print(f"    (H_{name} psi)_{j+1} = {s}")
        print(f"    verified: -1/2 Delta_6 (T_k m) = sum_j T_j (H_{name}^kin)_jk m for all {nchk} (k, monomial of degree <= 3): OK\n")
