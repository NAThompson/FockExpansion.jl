"""Audit of Theorem 1, Step B1 and the explicit first-order solution (own derivation).
(1) B1 identities D tau = m, D^2 P = 2 Ya, D(s - tau V1) = (Z1/2) P/Q1^{3/2}-part, for s0 = f(p,L) + k(q,p)(T-E), k arbitrary;
(2) residue at infinity of (Z1/2) P dt / Q1^{3/2};
(3) shear kernel = kernel of q -> L(q,p); (4) {f(p,L),V1} = Z1 (q1.u)/r1^3 with u at fixed L; explicit solution, nuclear and pair;
(5) Runge-Lenz controls: nuclear condition passes, pair residue fails; f = p1^2 passes nuclear, fails pair."""
import sympy as sp, random
from sympy import Rational as Q
random.seed(3)
q1 = sp.Matrix(sp.symbols('x1:4')); q2 = sp.Matrix(sp.symbols('y1:4'))
p1 = sp.Matrix(sp.symbols('k1:4')); p2 = sp.Matrix(sp.symbols('l1:4'))
qs = list(q1) + list(q2); ps = list(p1) + list(p2)
E, Z1, lam = sp.symbols('E Z1 lam')
T = (p1.dot(p1) + p2.dot(p2)) / 2
Lv = q1.cross(p1) + q2.cross(p2)
D = lambda A: sum(ps[j] * sp.diff(A, qs[j]) for j in range(6))
PB = lambda A, B: sum(sp.diff(A, ps[j]) * sp.diff(B, qs[j]) - sp.diff(A, qs[j]) * sp.diff(B, ps[j]) for j in range(6))
a = p1.dot(p1); B1 = q1.dot(p1); Q1 = q1.dot(q1); r1 = sp.sqrt(Q1); l1 = q1.cross(p1)
qq = q1 - q2; v = p1 - p2; r12 = sp.sqrt(qq.dot(qq))
num = {s: Q(random.randint(-7, 7), random.randint(1, 4)) for s in qs + ps}
def onshell_zero(expr, trials=3):
    """expr == 0 on the shell: evaluate exactly at rational points with E := T(p) (any rational point lies on its own shell)."""
    for _ in range(trials):
        pt = {s: Q(random.randint(-7, 7), random.randint(1, 4)) for s in qs + ps}
        pt[E] = T.subs(pt)
        if sp.nsimplify(sp.simplify(expr.subs(pt))) != 0: return False
    return True

# (1) B1 with a nontrivial m
Ls = sp.symbols('L1:4')
fPL = (p1[0] * p2[1] + 3 * p2[2]**2) * Ls[0] * Ls[2] + p1[2] * Ls[1]**2 + 5 * Ls[0]            # some f(p,L)
f = fPL.subs(dict(zip(Ls, Lv)))
kk = q1[0] * q2[1] * p1[2] + q1[2]**2 * p2[0] * p1[1] + q2[2] / (1 + q1[1]**2)                # arbitrary k(q,p)
s0 = f + kk * (T - E)
m = sp.together(D(s0) / (T - E)); m = sp.simplify(m)
print('(1) D s0 = m (T-E) with m = D k:', sp.simplify(m - D(kk)) == 0)
Y = lambda G: PB(s0, G)
Ya = Y(a); tau = (Y(B1) - (B1 / a) * Ya) / a
P = Y(Q1) - tau * D(Q1)
print('    D tau = m on shell:', onshell_zero(D(tau) - m))
print('    D^2 P = 2 Ya on shell:', onshell_zero(D(D(P)) - 2 * Ya), '   D^3 P = 0 on shell:', onshell_zero(D(D(D(P)))))
V1 = -Z1 / r1
print('    Y V1 + m V1 - D(tau V1) = (Z1/2) P / Q1^{3/2} on shell:',
      onshell_zero(Y(V1) + m * V1 - D(tau * V1) - Z1 / 2 * P / Q1**sp.Rational(3, 2)))
print('    here Ya on shell is', 'zero' if onshell_zero(Ya) else 'nonzero', '(f = f(p,L): shear invariant, as it must be)')

# (2) residue at infinity on z^2 = Q1(t) = a t^2 + 2 B t + Q
t, A_, B_, C_, P0, P1_, P2_, w = sp.symbols('t A B C P0 P1 P2 w', positive=True)
integrand = (P0 + P1_ * t + P2_ * t**2) / (A_ * t**2 + 2 * B_ * t + C_)**sp.Rational(3, 2)
ser = sp.series(integrand.subs(t, 1 / w), w, 0, 3).removeO()
print('(2) coefficient of 1/t at t -> +infinity of P/Q1^{3/2}:', sp.simplify(ser.coeff(w, 1)), ' (P2 = Ya, A = a): log term unless Ya = 0')

# (3) shears
M = sp.Matrix([[sp.diff(Lv[i], s) for s in qs] for i in range(3)])            # dL/dq, 3x6
W = sp.Matrix([list(2 * p1) + [0, 0, 0], [0, 0, 0] + list(2 * p2), list(p2) + list(p1)]).T
print('(3) L(.,p) kills the three shears:', sp.simplify(M * W) == sp.zeros(3, 3),
      '; rank dL/dq =', M.subs(num).rank(), '; rank shears =', W.subs(num).rank())

# (4) transport right side and explicit solutions
u = sp.Matrix([sp.diff(fPL, s) for s in p1]).subs(dict(zip(Ls, Lv)))             # d f/d p1 at fixed L
u2 = sp.Matrix([sp.diff(fPL, s) for s in p2]).subs(dict(zip(Ls, Lv)))
print('(4) {f(p,L(q,p)), V1} = Z1 (q1.u)/r1^3, u = df/dp1 at FIXED L:', sp.simplify(PB(f, V1) - Z1 * q1.dot(u) / r1**3) == 0)
Phi = -Z1 * q1.cross(u).dot(l1) / (l1.dot(l1) * r1)
print('    D Phi = {f,V1} for Phi = -Z1 (q1 x u).l1/(|l1|^2 r1):', sp.simplify(D(Phi) - PB(f, V1)) == 0)
V12 = lam / r12; om = u - u2; qv = qq.cross(v)
Phi12 = lam * qq.cross(om).dot(qv) / (qv.dot(qv) * r12)
print('    {f,V12} = -lam (q.omega)/r12^3:', sp.simplify(PB(f, V12) + lam * qq.dot(om) / r12**3) == 0)
print('    D Phi12 = {f,V12} for Phi12 = +lam (q x omega).(q x v)/(|q x v|^2 r12):', sp.simplify(D(Phi12) - PB(f, V12)) == 0)
# dependence on the extension of f off the shell: f -> f + g (T-E) changes u by g p1 and Phi by g V1
g = sp.Function('g')(*ps, *Ls)
print('    (q1 x p1).l1/|l1|^2 = 1, so u -> u + g p1 changes Phi by g V1:', sp.simplify(q1.cross(p1).dot(l1) / l1.dot(l1)) == 1)

# (5) controls
for kcomp in range(3):
    fRL = p1.cross(l1)[kcomp]
    ell = sp.symbols('m1:4'); ellv = sp.Matrix(ell)
    uRL = sp.Matrix([sp.diff(p1.cross(ellv)[kcomp], s) for s in p1]).subs(dict(zip(ell, l1)))    # at fixed l1
    PhiRL = sp.simplify(-Z1 * q1.cross(uRL).dot(l1) / (l1.dot(l1) * r1))
    N = sp.expand(q1.cross(uRL).dot(l1)); N2 = sp.expand(p1.cross(uRL).dot(l1))
    q_, rem = sp.div(N, sp.expand(l1.dot(l1)), *ps); q2_, rem2 = sp.div(N2, sp.expand(l1.dot(l1)), *ps)
    print(f'(5) Runge-Lenz k={kcomp+1}: Phi = {PhiRL};  (q1xu).l1 = ({q_})|l1|^2 + {rem};  (p1xu).l1 = ({q2_})|l1|^2 + {rem2}')
    Yv2 = sp.expand(PB(fRL, v.dot(v)))
    print('      pair residue Y|v|^2 for the nuclear Runge-Lenz symbol:', 'NONZERO (fails)' if Yv2 != 0 else 'zero')
fa = a; ua = sp.Matrix([sp.diff(fa, s) for s in p1]); u2a = sp.Matrix([sp.diff(fa, s) for s in p2])
print('    f = p1^2: nuclear Phi =', sp.simplify(-Z1 * q1.cross(ua).dot(l1) / (l1.dot(l1) * r1)), '(regular: = 2 V1);  Y|v|^2 = 0:', sp.expand(PB(fa, v.dot(v))) == 0)
Npair = sp.expand(qq.cross(ua - u2a).dot(qv))
G = sp.groebner([sp.expand(qv.dot(qv)).subs({s: num[s] for s in qs}), 2 * T - 3], *ps, order='grevlex')
print('    f = p1^2: pair numerator (q x omega).(q x v) in the ideal (|q x v|^2, T - E) at a rational q, E = 3/2:',
      G.reduce(Npair.subs({s: num[s] for s in qs}))[1] == 0, '(False = pole, fails)')
Gn = sp.groebner([sp.expand(l1.dot(l1)).subs({s: num[s] for s in qs}), 2 * T - 3], *ps, order='grevlex')
print('    f = p1.p2: nuclear numerator (q1 x p2).l1 in the ideal (|l1|^2, T - E):',
      Gn.reduce(sp.expand(q1.cross(p2).dot(l1)).subs({s: num[s] for s in qs}))[1] == 0, '(False = pole, fails)')
