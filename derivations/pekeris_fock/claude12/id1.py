import sys, mpmath as mp
sys.path.insert(0, '/Users/nathompson7/Documents/Codex/2026-09-05/how-much-compu/outputs/claude_work')
from pslq_grid import identify
from vals import agreed
A = agreed(144, 176)
mp.mp.dps = 200
pi, G, l2 = mp.pi, mp.catalan, mp.log(2)
bases = {'alg': [1, 1/pi, 1/pi**2],
         'w2': [1, 1/pi, 1/pi**2, 1/pi**3, l2/pi, l2/pi**2, G/pi, G/pi**2],
         }
for key in sys.argv[1:]:
    nm, l, m = key.split(',')
    v, dg = A[(nm, int(l), int(m))]
    print('=====', key, dg, mp.nstr(v, 40))
    identify(v, dg - 5, bases, verbose=True, expansions=False)
