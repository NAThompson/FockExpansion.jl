# Identify the fitted module coefficients (coef_<k>_1.txt from fit13.jl) in Q(pi) with the project PSLQ protocol and assemble
# exact sympy expressions for R^4 * L4+[T_k] (homogeneous of degree 4 in r1, r2, r12; R^2 = r1^2 + r2^2).
# The Y4 part (a_k Y40 + b_k Y42) is split off with the convention: the remaining "1"-polynomial has no r12^4 and no r1^4 term
# on the R = 1 slice in the basis r1^i r2^j r12^k (j <= 1).
import sys, re, pickle
sys.path.insert(0, '/Users/nathompson7/Documents/Codex/2026-09-05/how-much-compu/outputs/claude_work')
from pslq_grid import identify
import sympy as S
from mpmath import mp, mpf, pi
mp.dps = 70
DIG = 40
NAMES = {1: 'sigma/xi', 2: 'sigma*s/xi', 3: 'V1*xi', 4: 'V1*xi^3', 5: 'sigma*xi', 6: 'sigma/(xi*s)', 9: 'chi'}
r1, r2, r12, R, PI = S.symbols('r1 r2 r12 R pi', positive=True)
basis = {'pi': [mpf(1), pi, pi**2, 1 / pi, 1 / pi**2]}
sb = [S.Integer(1), PI, PI**2, 1 / PI, 1 / PI**2]
cache = {}
def ident(x):
    key = mp.nstr(x, 30)
    if key not in cache:
        hits = identify(x, DIG, basis, verbose=False, expansions=False)
        h = [r for t, r in hits if t.startswith('x[x*1]')]
        cache[key] = None if not h else -sum(S.Integer(c) * b for c, b in zip(h[0][1:], sb)) / h[0][0]
    return cache[key]
out = {}
log = open('ident13.txt', 'w')
for k, name in NAMES.items():
    co = {}
    for line in open(f'coef_{k}_1.txt'):
        lab, val = [s.strip() for s in line.split('|')]
        atom, mono = lab.split(' ', 1)
        co[(atom,) + tuple(int(t) for t in re.findall(r'\^(\d+)', mono))] = mpf(val)
    # split off the harmonics: Y40 = 16 r1^4 - 16 r1^2 + 3, Y42 = 3/2 - 3 r12^2 + 3/2 r12^4 - 2 r1^2 + 2 r1^4 on R = 1
    b = co[('1', 0, 0, 4)] / mpf(1.5)
    a = (co[('1', 4, 0, 0)] - 2 * b) / 16
    for key, (ya, yb) in {('1', 0, 0, 0): (3, 1.5), ('1', 0, 0, 2): (0, -3), ('1', 0, 0, 4): (0, 1.5), ('1', 2, 0, 0): (-16, -2), ('1', 4, 0, 0): (16, 2)}.items():
        co[key] -= a * ya + b * mpf(yb)
    terms = {}; bad = 0; nz = 0
    for (atom, i, j, kk), x in sorted(co.items()):
        if abs(x) < mpf(10)**-38:
            continue
        nz += 1
        e = ident(x)
        log.write(f'{name} | {atom} r1^{i} r2^{j} r12^{kk} | {mp.nstr(x, 42)} | {e}\n')
        if e is None:
            bad += 1; continue
        m = i + j + kk + (1 if atom == 'V' else 0)
        terms[atom] = terms.get(atom, 0) + e * r1**i * r2**j * r12**kk * R**(4 - m)
    log.write(f'{name} | Y40 | {mp.nstr(a, 50)}\n{name} | Y42 | {mp.nstr(b, 50)}\n')
    print(f'--- L4+[{name}]: nonzero {nz}, unidentified {bad};  a = {mp.nstr(a, 48)}, b = {mp.nstr(b, 48)}')
    for atom in terms:
        terms[atom] = S.factor(S.expand(terms[atom].subs(R, S.sqrt(r1**2 + r2**2))))
        print(f'  {atom}: {terms[atom]}')
    out[k] = (terms, a, b)
pickle.dump(out, open('closed13.pkl', 'wb'))
