# L4+[1/s], L4+[s] closed forms (zonal_s.py) against the 256-bit spectral data claude13/d80.txt (columns 9, 10) and the ODE (mp.diff)
import mpmath as mp
mp.mp.dps = 70
def f_s(a):  return ((a - mp.pi / 2) * mp.cos(3 * a) / 45 - 17 * mp.sin(3 * a) / 450 + mp.pi * mp.cos(2 * a) / 40 - mp.pi / 72) / (mp.pi * mp.sin(a))
def f_is(a): return (-2 * (a - mp.pi / 2) * mp.cos(3 * a) + mp.sin(3 * a) - mp.pi) / (36 * mp.pi * mp.sin(a))
Y40 = lambda a: 4 * mp.cos(a)**2 - 1
for a in (mp.mpf('0.3'), mp.mpf('1.9')):
    for f, h, p0 in ((f_s, mp.sin, -8 / (15 * mp.pi)), (f_is, lambda x: 1 / mp.sin(x), 4 / (3 * mp.pi))):
        r = -4 * (mp.diff(f, a, 2) + 2 * mp.cot(a) * mp.diff(f, a)) - 32 * f(a) - (h(a) - p0 * Y40(a))
        print("ODE residual", mp.nstr(r, 5))
rows = [l.split() for l in open('../claude13/d80.txt') if not l.startswith('#')]
w1 = w2 = 0
for r in rows:
    a = mp.mpf(r[0])
    w1 = max(w1, abs(f_is(a) - mp.mpf(r[8]))); w2 = max(w2, abs(f_s(a) - mp.mpf(r[9])))
print(len(rows), "points: max |L4+[1/s] - spectral| =", mp.nstr(w1, 5), " max |L4+[s] - spectral| =", mp.nstr(w2, 5))
