# Exact PDE check of the closed forms: with F = R^4 L4+[T] (homogeneous of degree 4),
#   Delta_6 F + R^2 (T - p0 Y40 - p2 Y42) = 0,   (p0, p2) = Y4 projection of the source T (identified in Q(pi) here),
# symbolic derivatives (d/dz Cl2(z) = -log(2 sin(z/2))) evaluated with 100 digits at random points. The harmonic constants
# a, b drop out (Delta_6 R^4 Y4 = 0); they are kept symbolic to show it.
import sys, pickle, random, sympy as S
sys.path.insert(0, '/Users/nathompson7/Documents/Codex/2026-09-05/how-much-compu/outputs/claude_work')
from pslq_grid import identify
from mpmath import mp, mpf
mp.dps = 100
r1, r2, r12, pi = [S.Symbol(n, positive=True) for n in ('r1', 'r2', 'r12', 'pi')]
a_h, b_h = S.symbols('a_h b_h')
class Cl2(S.Function):
    def fdiff(self, argindex=1):
        return -S.log(2 * S.sin(self.args[0] / 2))
R2 = r1**2 + r2**2; R = S.sqrt(R2); P = S.sqrt(2 * R2 - r12**2); d, s = r1 - r2, r1 + r2; L5 = r12 * P + s * d
al = 2 * S.atan(r2 / r1); be = S.asin((R2 - r12**2) / R2)
DL = Cl2(al - be) + Cl2(pi + be - al) - Cl2(pi - al - be) - Cl2(al + be)
lg = be * S.log((2 * r1 * r2)**2 / L5**2) + (be + al) * S.log((s**2 - r12**2) / (2 * r1 * r2)) + (be - al) * S.log((r12**2 - d**2) / (2 * r1 * r2))
A = {'1': 1, 'alpha': al, 'L': S.log((s + r12) / R), 'U': lg - DL + pi * S.log((d + r12)**2 / L5), 'V': P * (be + pi / 2)}
Y40 = 4 * (r1**2 - r2**2)**2 - R2**2
Y42 = S.Rational(3, 2) * (R2 - r12**2)**2 - 2 * r1**2 * r2**2
xi = r12 / R; sg = (r1 + r2) / R; sn = 2 * r1 * r2 / R2; V1 = R / r1 + R / r2
SRC = {1: sg / xi, 2: sg * sn / xi, 3: V1 * xi, 4: V1 * xi**3, 5: sg * xi, 6: sg / (xi * sn)}
# Y4 projections of the sources from the spectral quadrature (header of d80.txt), identified in Q(pi)
proj = []
sb = [S.Integer(1), pi, pi**2, 1 / pi, 1 / pi**2]
for line in open('d80.txt'):
    if not line.startswith('# P4'):
        break
    t = line.split('|')
    e = []
    for x in t[1:3]:
        x = mpf(x.strip())
        if abs(x) < mpf(10)**-60:
            e.append(S.Integer(0)); continue
        hits = identify(x, 60, {'pi': [mpf(1), mp.pi, mp.pi**2, 1 / mp.pi, 1 / mp.pi**2]}, verbose=False, expansions=False)
        h = [r for tg, r in hits if tg.startswith('x[x*1]')]
        e.append(-sum(S.Integer(c) * b for c, b in zip(h[0][1:], sb)) / h[0][0] if h else None)
    proj.append(e)
    print('P4', t[0][5:].strip(), ':', e[0], '* Y40 +', e[1], '* Y42')
pickle.dump(proj, open('proj13.pkl', 'wb'))
T = pickle.load(open('closed13.pkl', 'rb'))
D = S.diff
random.seed(5)
pts = []
for _ in range(4):
    x1, x2 = mpf(random.uniform(0.3, 1.2)), mpf(random.uniform(0.3, 1.2))
    pts.append((x1, x2, abs(x1 - x2) + (x1 + x2 - abs(x1 - x2)) * mpf(random.uniform(0.1, 0.9))))
for k in range(1, 7):
    terms = T[k][0]
    F = sum(terms[n] * A[n] for n in terms) + a_h * Y40 + b_h * Y42
    lap = (D(F, r1, 2) + 2 / r1 * D(F, r1) + D(F, r2, 2) + 2 / r2 * D(F, r2) + 2 * (D(F, r12, 2) + 2 / r12 * D(F, r12))
           + (r1**2 - r2**2 + r12**2) / (r1 * r12) * D(F, r1, r12) + (r2**2 - r1**2 + r12**2) / (r2 * r12) * D(F, r2, r12))
    p0, p2 = proj[k - 1]
    expr = lap + R2 * (SRC[k] - p0 * Y40 / R2**2 - p2 * Y42 / R2**2)
    f = S.lambdify((r1, r2, r12, pi, a_h, b_h), expr, modules=[{'Cl2': lambda z: mp.clsin(2, z)}, 'mpmath'])
    g = S.lambdify((r1, r2, r12), R2 * SRC[k], modules='mpmath')
    print(f'F{k}: PDE residual / |source| at 4 random points:', [mp.nstr(abs(f(*p, mp.pi, mpf('0.123'), mpf('-0.456')) / g(*p)), 3) for p in pts])
