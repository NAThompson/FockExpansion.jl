# Harmonic constants in the small basis <1, 1/pi, G/pi> (G = Catalan); psi41^(2) constants in <1, 1/pi, 1/pi^2, G/pi, G/pi^2>.
# Writes y4exact.txt (k, a, b as exact expressions) after checking them against the 100-digit quadrature values.
import sys
sys.path.insert(0, '/Users/nathompson7/Documents/Codex/2026-09-05/how-much-compu/outputs/claude_work')
from pslq_grid import identify
from mpmath import mp, mpf, pi, catalan
import sympy as S
mp.dps = 130
G = catalan
PI, Gs = S.pi, S.Catalan
out = open('y4exact.txt', 'w')
for line in open('y4_160.txt'):
    k, a, b = line.split()
    if k == '41':
        bas, sb = {'q': [mpf(1), 1 / pi, 1 / pi**2, G / pi, G / pi**2]}, [1, 1 / PI, 1 / PI**2, Gs / PI, Gs / PI**2]
    else:
        bas, sb = {'q': [mpf(1), 1 / pi, G / pi]}, [1, 1 / PI, Gs / PI]
    res = []
    for lab, x in (('a', a), ('b', b)):
        x = mpf(x)
        hits = identify(x, 98, bas, verbose=False, expansions=False)
        h = [r for t, r in hits if t.startswith('x[x*1]')]
        e = S.simplify(-sum(S.Integer(c) * t for c, t in zip(h[0][1:], sb)) / h[0][0]) if h else None
        err = abs(mpf(S.N(e, 125)) - x) if e is not None else None
        print(k, lab, h[0] if h else 'NONE', '|', e, '| diff from quadrature', mp.nstr(err, 3) if err is not None else '-', flush=True)
        res.append(str(e))
    out.write(f'{k} | {res[0]} | {res[1]}\n')
