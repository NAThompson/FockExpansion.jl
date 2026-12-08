"""Independent exact checks for REVIEW_3; imports none of the author's code."""
import sympy as s


def wedge(a, b):
    return s.det(s.Matrix.hstack(a, b))


def check(label, condition):
    assert condition, label
    print('PASS:', label, flush=True)


x1, y1, x2, y2, u1, v1, u2, v2 = s.symbols('x1 y1 x2 y2 u1 v1 u2 v2')
q1, q2 = s.Matrix([x1, y1]), s.Matrix([x2, y2])
p1, p2 = s.Matrix([u1, v1]), s.Matrix([u2, v2])
qs, ps = list(q1) + list(q2), list(p1) + list(p2)
N, L = wedge(q1, q2), wedge(q1, p1) + wedge(q2, p2)
T2 = p1.dot(p1) + p2.dot(p2)
D = lambda f: s.expand(sum(p * s.diff(f, q) for q, p in zip(qs, ps)))
DN = D(N)
check('D preserves L and the energy shell', D(L) == 0 and D(T2) == 0)

# Inverse distance momenta, rescaled by the respective distances.
a, b, c = s.symbols('a b c')
d = q1 - q2
lift = {u1: a*x1 + c*(x1-x2), v1: a*y1 + c*(y1-y2),
        u2: b*x2 - c*(x1-x2), v2: b*y2 - c*(y1-y2)}
etas = [-wedge(p1, d)/N, -wedge(p2, d)/N, -wedge(q1, p1)/N]
check('inverse quotient momenta have q-only denominator N',
      all(s.cancel(f.subs(lift) - target) == 0 for f, target in zip(etas, [a, b, c])))

# Generic collinearity q1=x e_x, q2=y e_x; transverse momenta (y z,-x z).
x, y, u, v, z, E = s.symbols('x y u v z E')
col = {x1: x, y1: 0, x2: y, y2: 0,
       u1: u, v1: y*z, u2: v, v2: -x*z}
R = x*x + y*y
check('generic collinear L=0 and DN=-R z',
      s.expand(L.subs(col)) == 0 and s.expand(DN.subs(col) + R*z) == 0)
Q = u*u + v*v + R*z*z - 2*E
check('generic shell fibre has rank-three quadratic part for every E',
      s.expand(T2.subs(col) - 2*E - Q) == 0 and s.det(s.hessian(Q, (u, v, z))) == 8*R)
# Rank >=3 prohibits a quadratic from factoring into two affine linear factors.
for energy in (s.Rational(-29, 10), 0, s.Rational(15, 2)):
    roots = s.solve((u*u + v*v - 2*energy).subs(v, 1), u)
    check('DN=0 meets the nonzero shell fibre, E='+str(energy),
          bool(roots) and all(s.simplify(Q.subs({E: energy, z: 0, v: 1, u: r})) == 0 for r in roots))

# Formula for the leading coefficient of D(b/N^k), and rank-one source.
M = q1*q1.T + q2*q2.T
check('M at collinearity is R e_x e_x^T', M.subs(col) == s.diag(R, 0))
h11, h12, h22 = s.symbols('h11 h12 h22')
h = s.Matrix([[h11, h12], [h12, h22]])
G = s.I*s.trace(M*h)/2
check('source restricts to (i/2)R h11 and is independent of momentum',
      s.expand(G.subs(col) - s.I*R*h11/2) == 0)
bb = x1 + u1*y2
for k in (1, 2, 3):
    check('leading-pole identity k='+str(k),
          s.cancel(N**(k+1)*D(bb/N**k) - (N*D(bb)-k*bb*DN)) == 0)

# A nonzero constant cannot be in the ideal (DN,Q): its quotient is nonzero.
gb = s.groebner([z, Q], z, u, v, domain=s.QQ.frac_field(x, y, E))
check('DN is not a unit on the generic shell, arbitrary E', gb.reduce(s.Integer(1))[1] == 1)

# Explicit exception to the literal "every collinear q" over C at E != 0.
# q1=(1,i), q2=0 => L=0 forces p1=t(1,i), T2=p2^2.
t = s.symbols('t')
iso = {x1: 1, y1: s.I, x2: 0, y2: 0,
       u1: t, v1: s.I*t}
iso_DN = s.expand(DN.subs(iso))
check('isotropic exception: DN times another linear form equals 2E on shell',
      s.expand(iso_DN*(v2+s.I*u2) - T2.subs(iso)) == 0)
check('isotropic DN=0 and shell E=1 are inconsistent',
      list(s.groebner([L.subs(iso), iso_DN, T2.subs(iso)-2], t, u2, v2)) == [1])

# X_0 is singular at p=0; generic DN=0 witnesses can avoid this singular locus.
jac = s.Matrix([L, T2-2*E]).jacobian(qs+ps)
check('zero-energy singular point p=0, q nonzero has Jacobian rank one',
      jac.subs({x1: 1, y1: 0, x2: 2, y2: 0,
                u1: 0, v1: 0, u2: 0, v2: 0, E: 0}).rank() == 1)
check('nonzero zero-energy DN=0 witness is smooth',
      jac.subs({x1: 1, y1: 0, x2: 2, y2: 0,
                u1: 1, v1: 0, u2: s.I, v2: 0, E: 0}).rank() == 2)

# Dense directions determine the full symmetric in-plane tensor.
xx, yy = s.symbols('xx yy')
check('polarization recovers h11,h12,h22',
      s.Poly((s.Matrix([xx, yy]).T*h*s.Matrix([xx, yy]))[0], xx, yy).coeffs()
      == [h11, 2*h12, h22])
print('All independent REVIEW_3 checks passed.')
