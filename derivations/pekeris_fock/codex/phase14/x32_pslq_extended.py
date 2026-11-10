"""Search the two mixed-charge constants, within the stipulated chance cap."""
import re, json
from pathlib import Path
from mpmath import mp
mp.dps=230
ROOT=Path(__file__).resolve().parent
values={k:mp.mpf(v) for k,v in re.findall(r'(c[02]_[123]) = ([^\n]+)',(ROOT/'x32_n176.txt').read_text())}
P=mp.pi; L=mp.log(2); G=mp.catalan; Z=mp.zeta(3)
T=mp.im(mp.polylog(3,(1+1j)/2))
labels=['1','pi','pi^2','pi^3','pi^4','log2','pi*log2','pi^2*log2','pi^3*log2','log2^2','pi*log2^2','log2^3','G','pi*G','pi^2*G','zeta3','pi*zeta3','G*log2','ImLi3((1+i)/2)','pi*ImLi3((1+i)/2)','Li4(1/2)']
basis=[mp.mpf(1),P,P**2,P**3,P**4,L,P*L,P**2*L,P**3*L,L**2,P*L**2,L**3,G,P*G,P**2*G,Z,P*Z,G*L,T,P*T,mp.polylog(4,mp.mpf(1)/2)]
out=[]
def search(key,target,extra=()):
 vec=[target]+[x[1] for x in extra]+basis
 n=len(vec); digits=215; H=10**int((digits-10)//n)
 rel=mp.pslq(mp.matrix(vec),tol=mp.mpf('1e-208'),maxcoeff=H,maxsteps=20000)
 rec=dict(key=key,labels=[key]+[x[0] for x in extra]+labels,n=n,maxcoeff=H,digits=digits,relation=rel)
 if rel:
  rec['residual']=str(abs(mp.fdot(rel,vec)))
  rec['cap']=str(n*mp.log10(max(map(abs,rel))))
 print(json.dumps(rec),flush=True); out.append(rec)
# Positive control: a known-form combination, constructed independently of targets.
search('positive', (88-84*P+3*P**3+48*P*G-42*Z)/2160)
for power in (1,2):
 for k in ('c0_2','c2_2'):
  search(f'{k}*pi^{power}',values[k]*P**power)
search('c0_2*pi^2 paired',values['c0_2']*P**2,[('c2_2*pi^2',values['c2_2']*P**2)])
(ROOT/'x32_pslq_extended.json').write_text(json.dumps(out,indent=2)+'\n')
