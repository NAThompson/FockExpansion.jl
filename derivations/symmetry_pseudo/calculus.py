"""Checks (exact expressions evaluated at random rational points, 40 digits; 0 means < 1e-30) of the formulas of README sections 1-3.   Run: ~/.venvs/sao/bin/python calculus.py -> out_calculus.txt
1. D[-(q1 x u).l1/(|l1|^2 r1)] = (q1.u)/r1^3 and the pair analogue, as identities off the shell (u, w constant vectors).
2. s1_1 = {f, W1}, W1 = -(1/(2 sqrt a)) log((B1 + sqrt a r1)/(B1 - sqrt a r1)), for f = p1_x, (p1 x l1)_x (Runge-Lenz: -x/r).
3. First-order obstruction: residue at infinity of {F, V1} dt is -+ (1/2) {F, a}/a^(3/2); example F = x1 p2_y - y2 p1_x.
4. Weyl symbols G(L) commute with V(r1, r2, r12): odd theta-derivatives of V(q + theta tau x q) vanish at theta = 0.
5. Hydrogen control: p_inf = k (k l x A - Z A)/(k^2 l^2 + Z^2), k = sqrt(p^2 - 2Z/r), A = p x l - Z q/r, is an exact
   algebraic integral; its Z-expansion s0 + Z s1 + Z^2 s2 satisfies D s1 = {s0, V}, D s2 = {s1, V}, and
   s1 = -(q x e).l/(l^2 r) - (p x l)/(sqrt a l^2)  (the rational formula plus a free invariant).
"""
import sys
import random
import sympy as sp

out = open("out_calculus.txt", "w")
random.seed(3)


def Z0(e, n=3):
    """max |e| over n random rational points, 40-digit arithmetic (0 means < 1e-30)"""
    syms = sorted(e.free_symbols, key=str)
    m = 0
    for _ in range(n):
        v = {s_: sp.Rational(random.randint(1, 40), random.randint(7, 13)) * random.choice([1, -1]) for s_ in syms}
        m = max(m, abs(complex(sp.N(e.subs(v), 40))))
    return 0 if m < 1e-30 else m



def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.write(s + "\n")


q = sp.Matrix(sp.symbols("x y z", real=True))
p = sp.Matrix(sp.symbols("p_x p_y p_z", real=True))
q2 = sp.Matrix(sp.symbols("x2 y2 z2", real=True))
p2 = sp.Matrix(sp.symbols("p2_x p2_y p2_z", real=True))
u = sp.Matrix(sp.symbols("u_x u_y u_z"))
r = sp.sqrt(q.dot(q))
l = q.cross(p)
a = p.dot(p)
B = q.dot(p)
D1 = lambda e: sum(p[i] * sp.diff(e, q[i]) for i in range(3))
D2 = lambda e: D1(e) + sum(p2[i] * sp.diff(e, q2[i]) for i in range(3))

P("== 1. first-order formulas ==")
s11 = -(q.cross(u)).dot(l) / (l.dot(l) * r)
P("  D s1_1 - (q1.u)/r1^3 =", Z0(D1(s11) - q.dot(u) / r**3))
d, v = q - q2, p - p2
r12 = sp.sqrt(d.dot(d))
m = d.cross(v)
s112 = (d.cross(u)).dot(m) / (m.dot(m) * r12)
P("  D s1_12 - (-(q.w)/r12^3) =", Z0(D2(s112) + d.dot(u) / r12**3), "  [{f, 1/r12} = -(q.w)/r12^3]")

P("== 2. s1_1 = {f, W1} ==")
W = -sp.log((B + sp.sqrt(a) * r) / (B - sp.sqrt(a) * r)) / (2 * sp.sqrt(a))
P("  D W1 + 1/r1 =", Z0(D1(W) + 1 / r))
br = lambda f, g: sum(sp.diff(f, p[i]) * sp.diff(g, q[i]) - sp.diff(f, q[i]) * sp.diff(g, p[i]) for i in range(3))
f1 = p[0]
P("  f = p_x:        {f, W1} - s1_1[u = e_x] =", Z0(br(f1, W) - s11.subs({u[0]: 1, u[1]: 0, u[2]: 0})))
f2 = p.cross(l)[0]
P("  f = (p x l)_x:  {f, W1} - (-x/r) =", Z0(br(f2, W) + q[0] / r))
P("== 3. first-order residue at infinity ==")
t = sp.symbols("t")
F = q[0] * p2[1] - q2[1] * p[0]  # a free invariant (D F = 0) that does not commute with a = p1^2
src = sum(sp.diff(F, p[i]) * q[i] for i in range(3)) / r**3  # {F, V1}, V1 = -1/r  (F has no p1: use full bracket)
brk = lambda f, g: sum(sp.diff(f, pp) * sp.diff(g, qq) - sp.diff(f, qq) * sp.diff(g, pp) for qq, pp in zip(list(q) + list(q2), list(p) + list(p2)))
src = brk(F, -1 / r)
sub = {q[i]: q[i] + t * p[i] for i in range(3)}
sub.update({q2[i]: q2[i] + t * p2[i] for i in range(3)})
on = src.subs(sub, simultaneous=True)
lead = sp.limit(on * t, t, sp.oo)
P("  D F =", sp.expand(D2(F)), ";  F = x1 p2_y - y2 p1_x: lim t {F,V1}(q+tp) - (1/2){F,a}/a^(3/2) =", Z0(lead - brk(F, a) / (2 * a ** sp.Rational(3, 2))), ";  (1/2){F,a}/a^(3/2) =", Z0(brk(F, a) / (2 * a ** sp.Rational(3, 2))))

P("== 4. Weyl symbols G(L) and V ==")
th = sp.symbols("theta")
tau = sp.Matrix(sp.symbols("tau1 tau2 tau3"))
Vg = sp.Function("V")
qa, qb = q + th * tau.cross(q), q2 + th * tau.cross(q2)
inv = [sp.expand(qa.dot(qa)), sp.expand(qb.dot(qb)), sp.expand(qa.dot(qb))]
P("  q_a.q_b at q + theta tau x q are even in theta:", [sp.expand(e - e.subs(th, -th)) for e in inv])
Vex = 1 / sp.sqrt((qa - qb).dot(qa - qb)) - 2 / sp.sqrt(qa.dot(qa))
for k in (1, 3, 5):
    P(f"  d^{k}/dtheta^{k} V(q + theta tau x q) at 0 (V = 1/r12 - 2/r1):", Z0(sp.diff(Vex, th, k).subs(th, 0)))
    out.flush()

P("== 5. hydrogen control: asymptotic momentum ==")
Z = sp.symbols("Z")
k = sp.sqrt(a - 2 * Z / r)
A = p.cross(l) - Z * q / r
pinf = k * (k * l.cross(A) - Z * A) / (k**2 * l.dot(l) + Z**2)
h = a / 2 - Z / r
random.seed(1)
vals = {s: sp.Rational(random.randint(-9, 9), 7) + sp.Rational(1, 3) for s in list(q) + list(p)}
ex = [sp.N(br(h, pinf[i]).subs(vals).subs(Z, sp.Rational(3, 5)), 30) for i in range(3)]
P("  {h, p_inf} at a rational point (Z = 3/5):", [sp.nsimplify(e, tolerance=1e-25) for e in ex])
ser = [sp.series(pinf[i], Z, 0, 3).removeO() for i in range(3)]
c0 = [e.coeff(Z, 0) for e in ser]
c1 = [e.coeff(Z, 1) for e in ser]
c2 = [e.coeff(Z, 2) for e in ser]
num = lambda e: complex(sp.N(e.subs(vals), 25))
P("  s0 - p:", [abs(num(c0[i] - p[i])) < 1e-20 for i in range(3)])
ok1, ok2, okf = [], [], []
for i in range(3):
    e = sp.Matrix([1 if j == i else 0 for j in range(3)])
    rat = -(q.cross(e)).dot(l) / (l.dot(l) * r) - p.cross(l)[i] / (sp.sqrt(a) * l.dot(l))
    okf.append(abs(num(c1[i] - rat)))
    ok1.append(abs(num(D1(c1[i]) - br(p[i], -1 / r))))
    ok2.append(abs(num(D1(c2[i]) - br(c1[i], -1 / r))))
P("  |s1 - (rational formula + invariant)| :", ["%.1e" % x for x in okf])
P("  |D s1 - {s0, V}|, |D s2 - {s1, V}| (V = -1/r):", ["%.1e" % x for x in ok1], ["%.1e" % x for x in ok2])
out.close()
