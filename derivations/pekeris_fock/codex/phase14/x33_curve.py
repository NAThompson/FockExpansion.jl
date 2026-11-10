"""Hermite reduction of the surviving A5 highest-dilog differential."""
import json
from pathlib import Path
import sympy as S
import mpmath as m
O=Path(__file__).resolve().parent
data=json.loads((O/'x33_maxweight.json').read_text());t=S.Symbol('t')
res={}
for key,row in data['specializations'].items():
    J=S.sympify(row['J']);P=S.sympify(row['quartic']);D=S.sympify(row['D']);b=2*t*t-2*t+1
    den=b**4*D**2
    cs=S.symbols('c:12'); rs=S.symbols('r:5')
    A=sum(cs[k]*t**k for k in range(len(cs)))/den
    rem=rs[0]+rs[1]*t+rs[2]*t*t+(rs[3]*t+rs[4])/b
    expr=S.Poly(S.cancel(P*S.diff(A,t)+S.diff(P,t)*A/2+rem-J).as_numer_denom()[0],t)
    sol=S.linsolve(expr.all_coeffs(),cs+rs)
    print(key,'solutions',sol,flush=True)
    if sol is not S.EmptySet and len(sol):
        vv=list(sol)[0];sub=dict(zip(cs+rs,vv))
        AA=S.factor(A.subs(sub));rr=S.factor(rem.subs(sub))
        assert S.cancel(P*S.diff(AA,t)+S.diff(P,t)*AA/2+rr-J)==0
        rowout={'exact_part_A':str(AA),'remainder':str(rr),'certificate':True}
    else:
        rowout={'restricted_exact_reduction':False}
    m.mp.dps=85
    fun=S.lambdify(t,J,'mpmath');funP=S.lambdify(t,P,'mpmath')
    # t=sin(phi)^2 removes the endpoint square roots analytically.
    fD=S.lambdify(t,D,'mpmath')
    def F(phi):
        tt=m.sin(phi)**2
        return 2*fun(tt)/m.sqrt(fD(tt))
    val=m.quad(F,[0,m.pi/4,m.pi/2])
    rowout['half_real_oval_period']=m.nstr(val,82)
    print(key,'half oval period',m.nstr(val,82),flush=True)
    res[key]=rowout
(O/'x33_curve.json').write_text(json.dumps(res,indent=2)+'\n')
