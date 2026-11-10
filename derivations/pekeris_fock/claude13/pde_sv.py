# Exact check: f = -v (2 s + c (pi - 2 alpha))/48, v = s cos(theta), satisfies (Lambda^2 - 32) f = s v on 0 < alpha < pi/2
# (Lambda^2 = -4 [d_a^2 + 2 cot(a) d_a + (d_t^2 + cot(t) d_t)/sin(a)^2]); s v is orthogonal to Y40, Y42 (odd in cos theta), and
# f is C^1 across alpha = pi/2 after folding (d_a of the even extension: f_a(pi/2) = 0 is required).
import sympy as S
a, t = S.symbols('alpha theta', positive=True)
s, c = S.sin(a), S.cos(a)
f = -s * S.cos(t) * (2 * s + c * (S.pi - 2 * a)) / 48
lam = -4 * (S.diff(f, a, 2) + 2 * c / s * S.diff(f, a) + (S.diff(f, t, 2) + S.cos(t) / S.sin(t) * S.diff(f, t)) / s**2)
print('PDE residual:', S.simplify(lam - 32 * f - s * s * S.cos(t)))
print('d_alpha f at alpha = pi/2:', S.simplify(S.diff(f, a).subs(a, S.pi / 2)))
