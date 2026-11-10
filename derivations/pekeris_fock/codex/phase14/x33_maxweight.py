"""Exact maximal-dilog coefficients of the twice-inverted zonal master.
These expose an auxiliary curve; they do not alone prove a non-MPL result.
"""
import sympy as S
from pathlib import Path
import json

a,b,h=S.symbols('a b h', nonzero=True)
p1,p2,u,v,sg,t=S.symbols('p1 p2 u v sigma t')
z2=(1-h)/(1+h)
A={
 'inv':(1+z2,1+z2),
 'log':(-S.Rational(1,2)+z2/4,S.Rational(1,4)-z2/2),
 'xlog':((10-5*z2+z2*z2)/(20*(1+z2)),(1-5*z2+10*z2*z2)/(20*(1+z2)))
}
D=b-a*a
J={}; R={}
for k,(ap,am) in A.items():
    jj=S.factor(S.cancel(-(1+h)*(ap/(1+h)**3+am/(1-h)**3)/1152))
    rr=S.factor(S.cancel((1+h)*(ap/(1+h)**3-am/(1-h)**3)/1152/h))
    def even(f):
        n,q=map(S.expand,S.fraction(f))
        return S.factor(n.subs(h**2,1-b)/q.subs(h**2,1-b))
    jj=even(jj)
    rr=even(rr)
    assert h not in jj.free_symbols and h not in rr.free_symbols
    J[k]=jj*a*(4*a*a-3*b)
    R[k]=rr*(4*a*a-b)
    print(k,'R/h =',R[k],'; J =',J[k],flush=True)

def pdj(f,j):
    pj=(p1,p2)[j]; xj=(u,v)[j]
    return S.factor(S.cancel(S.diff(f,(p1,p2)[j])+S.diff(f,a)*xj+2*pj*S.diff(f,b)-f*(pj-a*xj)/D))

parts=[-J['inv']/3,S.Rational(7,3)*pdj(J['log'],1),S.Rational(5,3)*pdj(pdj(J['xlog'],1),1),sg*pdj(pdj(J['xlog'],0),1)]
raw=S.factor(S.cancel(sum(parts)))
print('source J =',raw,flush=True)
OUT=Path(__file__).resolve().parent
out={'convention':'coefficient of Li2(r+) is sqrt(1-b)*R+i*J/sqrt(b-a^2)',
     'master_R':{k:str(vv) for k,vv in R.items()},'master_J':{k:str(vv) for k,vv in J.items()},'source_J':str(raw), 'specializations':{}}
for sgval in (1,-1):
    sub={u:S.Rational(1,3),v:S.Rational(1,4),sg:sgval,p1:sgval*t,p2:1-t,a:sgval*t/3+(1-t)/4,b:t*t+(1-t)**2}
    rat=S.factor(raw.subs(sub, simultaneous=True))
    DD=S.factor(D.subs(sub, simultaneous=True)); P=S.factor(t*(1-t)*DD)
    key=str(sgval)
    out['specializations'][key]={'J':str(rat),'D':str(DD),'quartic':str(P),'discriminant':str(S.discriminant(P,t))}
    print('sign',sgval,'J',rat,'curve',P,'disc',S.discriminant(P,t),flush=True)
(OUT/'x33_maxweight.json').write_text(json.dumps(out,indent=2)+'\n')
