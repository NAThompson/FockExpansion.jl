"""Order <= 1 instance of the statement tested by E1' (own derivation, not the repository's first_order_r6.py).
S = S' + c f(C) with f = 1 is itself an operator of order <= ord S'; for ord <= 1:  S = a.grad + a0 is a symmetry
iff  a is a conformal Killing vector (nu := div a / 3),  grad(a0) = -(1/2) Lap a,  and
     a.grad V + nu (V - E) = 0.
1, 1/r1, 1/r2, 1/r12 are independent over C(x), so this splits into polynomial identities.  Result below: for
Z1 lam != 0 (weakest case Z2 = 0, E = 0) only rotations survive, a0 = const.  Hence every analytic S' of order <= 1
with H S' - R' H = (grad c.grad + Lap c / 2) is  S' = -c + kappa + w.L :  over F_6 iff c in F_6 + C."""
import sympy as sp
x = sp.symbols('x1:7'); tt = sp.symbols('t1:7'); bb = sp.symbols('b1:7'); lam = sp.Symbol('lam')
Om = sp.Matrix(6, 6, lambda i, j: 0)
om = []
for i in range(6):
    for j in range(i):
        s = sp.Symbol(f'o{i}{j}'); om.append(s); Om[i, j] = s; Om[j, i] = -s
X = sp.Matrix(x); B = sp.Matrix(bb)
a = sp.Matrix(tt) + Om*X + lam*X + 2*(B.dot(X))*X - B*(X.dot(X))
par = list(tt) + om + [lam] + list(bb); assert len(par) == 28
# conformal Killing check
nu = sp.expand(sum(sp.diff(a[i], x[i]) for i in range(6))/3)
assert all(sp.expand(sp.diff(a[i], x[j]) + sp.diff(a[j], x[i]) - (nu if i == j else 0)) == 0 for i in range(6) for j in range(6))
lap = [sp.expand(sum(sp.diff(a[i], v, 2) for v in x)) for i in range(6)]
print("Lap a =", lap, " (constant: a0 = -(1/2) Lap a . x + const = 4 b.x + const)")
q1, q2 = sp.Matrix(x[:3]), sp.Matrix(x[3:]); a1, a2 = a[:3, :], a[3:, :]
def cond(e): return sp.Poly(sp.expand(e), *x).coeffs()
c1 = cond(a1.dot(q1) - nu*q1.dot(q1))                       # coefficient of Z1 / r1^3
c2 = cond(a2.dot(q2) - nu*q2.dot(q2))                       # Z2
c12 = cond((a1-a2).dot(q1-q2) - nu*(q1-q2).dot(q1-q2))      # lam
cE = cond(nu)                                               # E
def dim(eqs):
    A, _ = sp.linear_eq_to_matrix(eqs, par); return 28 - A.rank(), A
for name, eqs in [("no coupling, E = 0", []), ("no coupling, E != 0", cE), ("Z1 only, E = 0", c1), ("lam only, E = 0", c12),
                  ("Z1, Z2, E = 0", c1+c2), ("Z1, lam (Z2 = 0), E = 0", c1+c12), ("Z1, lam, E != 0", c1+c12+cE),
                  ("Z1, Z2, lam, E != 0", c1+c2+c12+cE)]:
    n = dim(eqs)[0] if eqs else 28
    print(f" {name}: {n} vector fields (+1 for the constant) -> {n+1} first-order symmetries mod AH")
n, A = dim(c1+c12)
ns = A.nullspace()
print(" Z1 lam != 0: surviving fields:", [sp.simplify((a.T*1).subs(dict(zip(par, v)))) for v in ns])
