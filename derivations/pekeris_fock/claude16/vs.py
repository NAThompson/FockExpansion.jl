# L4+[v/s] = L4+[cos(theta)] = F(alpha) cos(theta):  F'' + 2 cot F' - 2F/sin^2 + 8F = -1/4, regular at 0, pi, even under alpha -> pi - alpha.
import sympy as sp
a, t = sp.symbols('alpha tau', real=True)
F1 = sp.sin(a)*sp.cos(a)
F2 = (3*sp.sin(3*a)*sp.sin(a) + sp.cos(3*a)*sp.cos(a))/sp.sin(a)**2
op = lambda F: sp.diff(F, a, 2) + 2*sp.cot(a)*sp.diff(F, a) - 2*F/sp.sin(a)**2 + 8*F
print(sp.simplify(op(F1)), sp.simplify(op(F2)))
Wr = sp.simplify((F1*sp.diff(F2, a) - F2*sp.diff(F1, a))*sp.sin(a)**2)
print('W sin^2 =', Wr)
rhs = -sp.Rational(1, 4)
I1 = sp.integrate(sp.simplify((F2*sp.sin(a)**2).subs(a, t)*rhs), (t, sp.pi/2, a))
I2 = sp.integrate(sp.simplify((F1*sp.sin(a)**2).subs(a, t)*rhs), (t, 0, a))
F = sp.simplify((F1*I1 - F2*I2)/Wr)
print('F =', sp.simplify(sp.expand_trig(F)))
print('residual', sp.simplify(op(F) + sp.Rational(1, 4)))
print(sp.series(F, a, 0, 2), '|', sp.simplify(F.subs(a, sp.pi - a) - F), '|', sp.limit(F, a, sp.pi))
