# Try to identify the harmonic (purity) constants a_k, b_k (y4_160.txt, ~100 digits) with the project PSLQ protocol.
import sys
sys.path.insert(0, '/Users/nathompson7/Documents/Codex/2026-09-05/how-much-compu/outputs/claude_work')
from pslq_grid import identify
from mpmath import mp, mpf, pi, catalan, log, zeta
mp.dps = 130
G, l2, z3 = catalan, log(2), zeta(3)
bases = {
    'Qpi': [mpf(1), pi, pi**2, 1 / pi, 1 / pi**2, 1 / pi**3],
    'ext': [mpf(1), 1 / pi, 1 / pi**2, G / pi, G / pi**2, l2 / pi, l2 / pi**2, z3 / pi**2, z3 / pi**3, pi, G, l2],
    'ext2': [mpf(1), 1 / pi, 1 / pi**2, 1 / pi**3, G / pi, G / pi**2, G / pi**3, l2 / pi, l2 / pi**2, l2 / pi**3, l2**2 / pi**2, z3 / pi**2, z3 / pi**3, G * l2 / pi**2],
}
names = {b: n for b, n in zip(bases, (['1', 'pi', 'pi^2', '1/pi', '1/pi^2', '1/pi^3'],
        ['1', '1/pi', '1/pi^2', 'G/pi', 'G/pi^2', 'ln2/pi', 'ln2/pi^2', 'z3/pi^2', 'z3/pi^3', 'pi', 'G', 'ln2'],
        ['1', '1/pi', '1/pi^2', '1/pi^3', 'G/pi', 'G/pi^2', 'G/pi^3', 'ln2/pi', 'ln2/pi^2', 'ln2/pi^3', 'ln2^2/pi^2', 'z3/pi^2', 'z3/pi^3', 'G ln2/pi^2']))}
for line in open('y4_160.txt'):
    k, a, b = line.split()
    for lab, x in (('a', a), ('b', b)):
        if k in ('5', '6') and lab == 'b':
            continue
        hits = identify(mpf(x), 98, bases, verbose=False, expansions=False)
        hs = [(t, r) for t, r in hits if t.startswith('x[x*1]')]
        print(k, lab, mp.nstr(mpf(x), 20), '->', hs if hs else 'NONE', flush=True)
