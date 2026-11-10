"""Elementary solutions g of (Lambda^2 - 21) g = Y_l / chord, chord = xi = sqrt(1-w) (centre e2) or sqrt(1-u) (centre e1),
u = cos(alpha), w = sin(alpha) cos(theta).  Lambda^2 = -4 Delta_S3,
Delta f(u,w) = (1-u^2) f_uu + (1-w^2) f_ww - 2uw f_uw - 3u f_u - 3w f_w."""
import sympy as sp
u, w = sp.symbols('u w')
def Lam(f):
    return -4 * ((1 - u**2) * sp.diff(f, u, 2) + (1 - w**2) * sp.diff(f, w, 2) - 2 * u * w * sp.diff(f, u, w)
                 - 3 * u * sp.diff(f, u) - 3 * w * sp.diff(f, w))
Y = {0: 4 * u**2 - 1, 2: (3 * w**2 - (1 - u**2)) / 2}
def solve(l, centre, deg=5, k=3):
    t = w if centre == 'e2' else u
    mons = [(i, j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    cs = sp.symbols(f'c0:{len(mons)}')
    P = sum(c * u**i * w**j for c, (i, j) in zip(cs, mons))
    g = P / sp.sqrt(1 - t)
    res = sp.expand(sp.simplify((Lam(g) - k * (k + 4) * g - Y[l] / sp.sqrt(1 - t)) * (1 - t)**sp.Rational(5, 2)))
    eqs = sp.Poly(res, u, w).coeffs()
    sol = sp.solve(eqs, cs, dict=True)
    if not sol: return None
    return sp.factor(P.subs(sol[0])), [c for c in cs if c not in sol[0]]
if __name__ == '__main__':
    for l in (0, 2):
        for centre in ('e2', 'e1'):
            print(l, centre, solve(l, centre))
