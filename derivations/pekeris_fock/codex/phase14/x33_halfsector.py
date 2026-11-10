"""Test finite Fourier reduction of the highest-weight classical source rows."""
import sympy as S
import json
from pathlib import Path
O=Path(__file__).resolve().parent
R,H=S.symbols('R H');raw=json.loads((O/'x33_separation.json').read_text())

def AX(f):
    cos=(R**4+R**-4)/2
    dx=lambda e:S.I*R*S.diff(e,R)/4
    return S.expand(dx(cos*dx(f))+2*cos*f)
res={}
for label,rows in raw.items():
    checks={}
    for atom,row in rows.items():
        e=S.expand(-S.sympify(row['coefficient'],locals={'R':R,'H':H})/16)
        coeff=lambda kk:S.expand(e).coeff(H,kk)
        gp=-S.Rational(8,5)*coeff(6);gm=-S.Rational(8,5)*coeff(-6)
        rp=S.factor(AX(gp)-S.Rational(9,8)*gm-coeff(2))
        rm=S.factor(AX(gm)-S.Rational(9,8)*gp-coeff(-2))
        # For atoms of X this tests the other coordinate Y; for atoms of Y,
        # interchange R,H and the overall sign of AX-AY first.
        if atom.startswith('L(w+') or atom.startswith('T(w+'):
            e=-e.xreplace({R:H,H:R})
            gp=-S.Rational(8,5)*S.expand(e).coeff(H,6);gm=-S.Rational(8,5)*S.expand(e).coeff(H,-6)
            rp=S.factor(AX(gp)-S.Rational(9,8)*gm-S.expand(e).coeff(H,2))
            rm=S.factor(AX(gm)-S.Rational(9,8)*gp-S.expand(e).coeff(H,-2))
        checks[atom]={'plus_residual':str(rp),'minus_residual':str(rm),'finite_halfsector':rp==0 and rm==0}
    res[label]=checks
    print(label,{k:v['finite_halfsector'] for k,v in checks.items()},flush=True)
(O/'x33_halfsector.json').write_text(json.dumps(res,indent=2)+'\n')
