# Closed forms of L4+[s] and L4+[1/s] (zonal about e1: an ODE in alpha), and the check of claude13's combination.
#   f = Wf/sin(alpha),  Wf'' + 9 Wf = -(h - p0 Y40) sin(alpha)/4,  Wf(0) = Wf(pi) = 0,  <f, Y40> = 0.
import sympy as sp
a, t = sp.symbols('alpha tau', real=True)
res = {}
for name, h in (('s', sp.sin(t)), ('1/s', 1 / sp.sin(t))):
    p0 = sp.integrate(h * sp.sin(3 * t) * sp.sin(t), (t, 0, sp.pi)) / (sp.pi / 2)        # P4 h = p0 Y40
    G = -(h * sp.sin(t) - p0 * sp.sin(3 * t)) / 4
    Wf = sp.integrate(sp.expand_trig(sp.sin(3 * (a - t))) * sp.expand(G), (t, 0, a)) / 3
    c = -sp.integrate(Wf * sp.sin(3 * a), (a, 0, sp.pi)) / (sp.pi / 2)
    Wf = sp.simplify(Wf + c * sp.sin(3 * a))
    f = sp.simplify(Wf / sp.sin(a))
    # verify
    r = sp.simplify(sp.diff(f, a, 2) + 2 * sp.cot(a) * sp.diff(f, a) + 8 * f + (h.subs(t, a) - p0 * sp.sin(3 * a) / sp.sin(a)) / 4)
    print(name, ": P4 = (", p0, ") Y40;  L4+ =", sp.simplify(sp.expand_trig(f)), ";  ODE residual", r, "; W(pi) =", sp.simplify(Wf.subs(a, sp.pi)))
    res[name] = f
comb = sp.simplify(2 * res['1/s'] + 5 * res['s'] + (sp.sin(a) + 8 * (4 * sp.cos(a)**2 - 1) / (15 * sp.pi)) / 4)
print("2 L4+[1/s] + 5 L4+[s] + (s + 8 Y40/(15 pi))/4 =", comb)
