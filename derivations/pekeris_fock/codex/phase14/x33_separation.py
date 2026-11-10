"""Fourier support of the weighted classical sources in separated X,Y."""
import sympy as S
import json
from pathlib import Path
O=Path(__file__).resolve().parent
data=json.loads((O/'x33_sources.json').read_text());t,q,R,H=S.symbols('t q R H');I=S.I
w=(1+I)/S.sqrt(2)
sa=(t*t+t**-2)/2;sb=-(q*q-q**-2)/(2*I)
weight=2*sa*sb
res={}
for label in ('A1_source','A2_source','A3_source','A4_source'):
    row=[S.sympify(e,locals={'t':t,'q':q}) for e in data['rows'][label]]
    rr={}
    for kk in range(8):
        expr=S.cancel(weight*row[kk]).subs({t:R*H/w,q:-I*H/R},simultaneous=True)
        expr=S.expand(S.cancel(expr))
        axis=H if kk>=4 else R
        support=sorted(set(ee.as_powers_dict().get(axis,S.Integer(0)) for ee in S.Add.make_args(expr)))
        rr[data['atoms'][kk]]={'other_coordinate_exponents_quarter':list(map(str,support)),'coefficient':str(expr)}
    res[label]=rr
    print(label,{k:v['other_coordinate_exponents_quarter'] for k,v in rr.items()},flush=True)
(O/'x33_separation.json').write_text(json.dumps(res,indent=2)+'\n')
