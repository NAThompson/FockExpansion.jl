"""Parse spectral_pieces logs. Keys are the line labels, e.g. 'N 1 1 chi l=0', 'tag 0101 l=2'."""
import mpmath as mp, re, os
HERE = os.path.dirname(os.path.abspath(__file__))
def load(n):
    d = {}
    for line in open(os.path.join(HERE, f'pieces_{n}.log')):
        m = re.match(r'((?:tag|tag42|N|M) .* l=\d) (\S+)$', line.strip())
        if m:
            d[m.group(1)] = mp.mpf(m.group(2))
    return d
def agreed(n1, n2, dps=400):
    mp.mp.dps = dps
    a, b = load(n1), load(n2)
    out = {}
    for k in b:
        diff = abs(a[k] - b[k])
        out[k] = (b[k], int(-mp.log10(diff)) if diff > 0 else dps)
    return out
if __name__ == '__main__':
    import sys
    for k, (v, dg) in agreed(int(sys.argv[1]), int(sys.argv[2])).items():
        print(k, dg, mp.nstr(v, 30))
