import json
from pathlib import Path
import sympy as s
p=Path(__file__).parent
r=json.loads((p/'resonance_exact.json').read_text())
lines=['# Exact first-log coefficients','', 'Each row is the coefficient vector of the polynomial multiplying log ρ, in the ordered basis shown. Coupling factors are removed. Exact expressions precede 32-significant-digit evaluations. All coefficients of Z1², Z1Z2, Z2², λ² and E vanish exactly.','']
for seed,out in r.items():
 lines += ['## Seed '+seed,'','Basis: `'+str(out['basis'])+'`.','']
 for pair in ['Z1lambda','Z2lambda']:
  vals=out['pairs'][pair]
  lines += [pair+':','', '`'+str(vals)+'`','', '`'+str([str(s.N(s.sympify(v),32)) for v in vals])+'`','']
(p/'LOG_TABLES.md').write_text('\n'.join(lines)+'\n')
