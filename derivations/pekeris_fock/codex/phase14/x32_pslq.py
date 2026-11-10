"""Conservative PSLQ search; input digits must be supported by quadrature refinement."""
import re, json, sys
from pathlib import Path
from mpmath import mp

ROOT=Path(__file__).resolve().parent
mp.dps=160
values={k:mp.mpf(v) for k,v in re.findall(r'(c[02]_[123]) = ([^\n]+)',(ROOT/'x32_n144.txt').read_text())}
P=mp.pi; L=mp.log(2); G=mp.catalan; Z=mp.zeta(3)
bases={
 'small':([mp.mpf(1),P,P**2,L,P*L,G,P*G,Z],['1','pi','pi^2','log2','pi*log2','G','pi*G','zeta3']),
 'weight3':([mp.mpf(1),P,P**2,P**3,L,P*L,P**2*L,L**2,P*L**2,L**3,G,P*G,Z],['1','pi','pi^2','pi^3','log2','pi*log2','pi^2*log2','log2^2','pi*log2^2','log2^3','G','pi*G','zeta3']),
}
out=[]
for name,(basis,labels) in bases.items():
 for power in (1,2,3):
  for key,c in values.items():
   vec=[c*P**power]+basis
   n=len(vec); digits=145; H=10**int((digits-10)//n)
   rel=mp.pslq(mp.matrix(vec),tol=mp.mpf('1e-140'),maxcoeff=H,maxsteps=10000)
   if rel:
    assert rel[0]!=0
    residual=abs(mp.fdot(rel,vec))
    cap=n*mp.log10(max(map(abs,rel)))
    record=dict(key=key,basis=name,power=power,labels=labels,relation=list(rel),residual=str(residual),chance_cap=str(cap),digits=digits)
    out.append(record)
    print(json.dumps(record),flush=True)
if not out: print('NO RELATIONS')
(ROOT/'x32_pslq.json').write_text(json.dumps(out,indent=2)+'\n')
