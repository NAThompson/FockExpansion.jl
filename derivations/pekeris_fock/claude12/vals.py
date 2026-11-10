"""Parse spectral logs; return {name: mpf} with agreed digits between two grids."""
import mpmath as mp, re, os
HERE = os.path.dirname(os.path.abspath(__file__))
def load(n, fname=None):
    d = {}
    for line in open(fname or os.path.join(HERE, f'spec_{n}.log')):
        m = re.match(r'(\S+) l=(\d) Z\^(\d) (\S+)', line)
        if m:
            d[(m.group(1), int(m.group(2)), int(m.group(3)))] = mp.mpf(m.group(4))
    return d
def agreed(n1, n2, dps=320, **kw):
    mp.mp.dps = dps
    a, b = load(n1, **kw), load(n2, **kw)
    out = {}
    for k in b:
        diff = abs(a[k] - b[k])
        out[k] = (b[k], int(-mp.log10(diff)) if diff > 0 else dps)
    return out
if __name__ == '__main__':
    import sys
    for k, (v, dg) in agreed(int(sys.argv[1]), int(sys.argv[2])).items():
        print(k, dg, mp.nstr(v, 30))
