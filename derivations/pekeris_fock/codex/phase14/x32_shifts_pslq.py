import re,json
from pathlib import Path
from mpmath import mp
mp.dps=230
root=Path(__file__).resolve().parent
values={k:mp.mpf(v) for k,v in re.findall(r'(shift[02]) = ([^\n]+)',(root/'x32_shifts144.txt').read_text())}
P=mp.pi; L=mp.log(2); G=mp.catalan; Z=mp.zeta(3)
basis=[mp.mpf(1),P,P**2,P**3,P**4,P*L,P**2*L,G,P*G,Z]
labels=['1','pi','pi^2','pi^3','pi^4','pi*log2','pi^2*log2','G','pi*G','zeta3']
out=[]
for key,c in values.items():
 vec=[c*P**2]+basis
 rel=mp.pslq(mp.matrix(vec),tol=mp.mpf('1e-205'),maxcoeff=10**12,maxsteps=20000)
 rec=dict(key=key,power=2,labels=labels,relation=rel,digits=215,maxcoeff=10**12,n=len(vec))
 if rel:
  rec['residual']=str(abs(mp.fdot(rel,vec)));rec['cap']=str(len(vec)*mp.log10(max(map(abs,rel))))
 print(json.dumps(rec),flush=True);out.append(rec)
(root/'x32_shifts_pslq.json').write_text(json.dumps(out,indent=2)+'\n')
