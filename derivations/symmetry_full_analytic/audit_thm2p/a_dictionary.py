"""Audit of Theorem 2', script A: the planar / Hopf-KS dictionary (README section 6), symbolically.

Planar configurations: z_i = q_ix + i q_iy, zb_i = q_ix - i q_iy independent complex variables;
p.dq = sum pi_i dz_i + pib_i dzb_i,  |p|^2 = 4 sum pi_i pib_i,  T = 2 sum pi_i pib_i.
w1 = z1 zb1 - z2 zb2, W := w2 + i w3 = 2 zb1 z2, Wb := w2 - i w3 = 2 z1 zb2   (w2 = 2 q1.q2, w3 = 2 q1^q2).
Bracket {A,B} = d_p A . d_q B - d_q A . d_p B, D = {T, .}.
"""
import sympy as sp

z1, zb1, z2, zb2 = sp.symbols('z1 zb1 z2 zb2')
p1, pb1, p2, pb2 = sp.symbols('pi1 pib1 pi2 pib2')
Q = [z1, zb1, z2, zb2]
P = [p1, pb1, p2, pb2]
I = sp.I


def pb(A, B):
    return sp.expand(sum(sp.diff(A, P[i]) * sp.diff(B, Q[i]) - sp.diff(A, Q[i]) * sp.diff(B, P[i]) for i in range(4)))


w1 = z1 * zb1 - z2 * zb2
W = 2 * zb1 * z2
Wb = 2 * z1 * zb2
w2 = (W + Wb) / 2
w3 = (W - Wb) / (2 * I)
w = [w1, w2, w3]
nw = z1 * zb1 + z2 * zb2            # |w| = rho^2
print("1. |w|^2 - w.w =", sp.expand(nw**2 - sum(c**2 for c in w)))
# real forms
qx1, qy1, qx2, qy2 = sp.symbols('qx1 qy1 qx2 qy2', real=True)
sub = {z1: qx1 + I * qy1, zb1: qx1 - I * qy1, z2: qx2 + I * qy2, zb2: qx2 - I * qy2}
print("   w1, w2, w3 in real coordinates:", [sp.expand(c.subs(sub)) for c in w],
      "(= r1^2 - r2^2, 2 q1.q2, 2 q1^q2)")

T = 2 * (p1 * pb1 + p2 * pb2)
Jr = z1 * p1 - zb1 * pb1 + z2 * p2 - zb2 * pb2     # i * (rotation generator)
print("2. {J, w_a} =", [pb(Jr, c) for c in w], "  {J, T} =", pb(Jr, T))

# fibre map p = (dw)^T xi
xi = sp.symbols('xi1 xi2 xi3')
pmap = {P[i]: sum(xi[a] * sp.diff(w[a], Q[i]) for a in range(3)) for i in range(4)}
print("3. J on p = dw^T xi:", sp.expand(Jr.subs(pmap)))
print("   |p|^2 - 4|w||xi|^2 on J=0:", sp.expand((2 * T).subs(pmap) - 4 * nw * sum(c**2 for c in xi)))
Jac = sp.Matrix(3, 4, lambda a, i: sp.diff(w[a], Q[i]))
minors = [sp.factor(Jac[:, [j for j in range(4) if j != i]].det()) for i in range(4)]
print("   3x3 minors of dw/dq:", minors, " (rank 3 iff |w| != 0 and q != 0)")

# explicit Xi_a(q,p) with Xi(q, dw^T xi) = xi, and its brackets
def ip(al, be):   # Euclidean inner product of covectors in complex coordinates
    return 2 * (al[0] * be[1] + al[1] * be[0] + al[2] * be[3] + al[3] * be[2])

dw = [[sp.diff(c, v) for v in Q] for c in w]
G = sp.Matrix(3, 3, lambda a, b: sp.expand(ip(dw[a], dw[b])))
print("4. <dw_a, dw_b> / |w| =", (G / nw).applyfunc(sp.simplify).tolist(), " (conformally flat, factor 4|w|)")
Xi = [ip(dw[a], P) / (4 * nw) for a in range(3)]
print("   Xi(q, dw^T xi) - xi:", [sp.simplify(X.subs(pmap) - xi[a]) for a, X in enumerate(Xi)])
print("   {Xi_a, w_b} (bracket convention: d_p d_q):", [[sp.simplify(pb(Xi[a], w[b])) for b in range(3)] for a in range(3)])
print("   {J, Xi_a}:", [sp.simplify(pb(Jr, X)) for X in Xi])
XX = [[sp.factor(sp.simplify(pb(Xi[a], Xi[b]))) for b in range(3)] for a in range(3)]
print("   {Xi_a, Xi_b} / J (must be regular: brackets vanish on J = 0):",
      [[sp.simplify(XX[a][b] / Jr) for b in range(3)] for a in range(3)])
rem = sp.simplify(T - 2 * nw * sum(X**2 for X in Xi))
print("   T - 2|w||Xi|^2 =", sp.factor(rem), " (a multiple of J^2)")
print("   => for f = f(w, Xi): {T, f} = {2|w||Xi|^2, f}_red mod J; and mod |Xi|^2 the latter is 4|w| Xi.grad_w f")

# D of weight-0 functions: direct test on a generic polynomial f(w, Xi)
c = sp.symbols('c0:6')
f = c[0] * w[0] * Xi[1] + c[1] * w[2]**2 * Xi[0] * Xi[2] + c[2] * w[1] * w[0] + c[3] * Xi[2]**2 * w[1] + c[4] * Xi[0] + c[5] * w[2] * Xi[1]
lhs = pb(T, f)
W1, W2, W3, X1, X2, X3 = sp.symbols('W1 W2 W3 X1 X2 X3')
fr = c[0] * W1 * X2 + c[1] * W3**2 * X1 * X3 + c[2] * W2 * W1 + c[3] * X3**2 * W2 + c[4] * X1 + c[5] * W3 * X2
nW = sp.sqrt(W1**2 + W2**2 + W3**2)
Tr = 2 * nW * (X1**2 + X2**2 + X3**2)
red = sum(sp.diff(Tr, X) * sp.diff(fr, Wc) - sp.diff(Tr, Wc) * sp.diff(fr, X) for X, Wc in zip((X1, X2, X3), (W1, W2, W3)))
red = red.subs({nW: nw}).subs({W1: w[0], W2: w[1], W3: w[2], X1: Xi[0], X2: Xi[1], X3: Xi[2]}, simultaneous=True)
red = red.subs(sp.sqrt(sp.expand(sum(c_**2 for c_ in w))), nw)
diff_ = sp.simplify((lhs - red).subs(pmap))
print("5. ({T, f} - {2|w||Xi|^2, f}_red) restricted to J = 0, test polynomial f:", diff_)

# the null cone of the fibre: xi1 = a b, xi2 - i xi3 = a^2, xi2 + i xi3 = -b^2
a, b = sp.symbols('a b')
cone = {xi[0]: a * b, xi[1]: (a**2 - b**2) / 2, xi[2]: I * (a**2 + b**2) / 2}
print("6. |xi|^2 on the cone:", sp.expand(sum(c_**2 for c_ in xi).subs(cone)))
u = b * z1 + a * z2
v = a * zb1 - b * zb2
for nm, mom, fac in (("pib1 (theta_+ /2)", pb1, a * u), ("pib2", pb2, -b * u), ("pi1 (theta_- /2)", p1, b * v), ("pi2", p2, a * v)):
    print("   %s on the cone - factorised form: %s" % (nm, sp.expand(pmap[mom].subs(cone) - fac)))
print("   theta_+ = 2a(b z1 + a z2), theta_- = 2b(a zb1 - b zb2): a constant spinor times a q-dependent one;")
print("   theta_- vanishes identically on a fibre only if zb1 = zb2 = 0 (then r1 = r2 = 0).")
# D z1 = theta_+ : the connection of the weight-m line bundle
print("7. D z1 =", pb(T, z1), "= theta_+;  D pib1 =", pb(T, pb1), " D pi1 =", pb(T, p1))
