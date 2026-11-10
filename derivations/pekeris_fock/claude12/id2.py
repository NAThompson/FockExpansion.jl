import sys, mpmath as mp
sys.path.insert(0, '/Users/nathompson7/Documents/Codex/2026-09-05/how-much-compu/outputs/claude_work')
from pslq_grid import identify
from pvals import agreed
n1, n2 = int(sys.argv[1]), int(sys.argv[2])
A = agreed(n1, n2)
mp.mp.dps = 400
pi, G, l2, z3 = mp.pi, mp.catalan, mp.log(2), mp.zeta(3)
L3 = mp.im(mp.polylog(3, (1 + 1j) / 2))
w3 = [1, pi, l2, pi**2, G, l2**2, pi*l2, z3, pi**2*l2, l2**3, pi*G, pi**3, pi*l2**2, G*l2, L3]
bases = {'alg': [1, 1/pi, 1/pi**2],
         'w2/pi2': [b/pi**2 for b in w3[:7]],
         'w3/pi2': [b/pi**2 for b in w3],
         }
pat = sys.argv[3]
for k, (v, dg) in A.items():
    if not k.startswith(pat): continue
    if abs(v) < mp.mpf(10)**(-dg + 5):
        print('=====', k, dg, 'ZERO'); continue
    print('=====', k, dg, mp.nstr(v, 40))
    for bn, B in bases.items():
        h = identify(v, dg - 5, {bn: B}, verbose=False, expansions=False)
        h = [x for x in h if x[0].startswith('x[x*1]')]
        if h:
            print('  ', h[0]); break
    else:
        print('   NO HIT')
