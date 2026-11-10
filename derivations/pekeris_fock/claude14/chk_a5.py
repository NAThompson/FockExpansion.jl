# A5 = L4+[psi41^(2)pure] from the one-dimensional integral (feyn2.py, r = 2) against the 256-bit spectral data (claude13/e80.txt).
# usage: python chk_a5.py dps first last   -> prints alpha theta integral data diff
from feyn2 import *
import time
mp.mp.dps = int(sys.argv[1]); i0, i1 = int(sys.argv[2]), int(sys.argv[3])
rows = [l.split() for l in open('ref41.txt')][i0:i1]
f = integrand_fn(2)
worst = 0
for row in rows:
    t = time.time()
    al, th = mp.mpf(row[0]), mp.mpf(row[1])
    v = value(f, al, th); d = v - mp.mpf(row[3])
    worst = max(worst, abs(d))
    print(mp.nstr(al, 12), mp.nstr(th, 12), mp.nstr(v, mp.mp.dps), mp.nstr(d, 5), "%.0fs" % (time.time() - t), flush=True)
print("# max |integral - spectral| =", mp.nstr(worst, 5))
