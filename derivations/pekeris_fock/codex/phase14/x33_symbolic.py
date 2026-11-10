"""Exact certificates: dilogarithm master PDE and non-exact curve differential."""
import sympy as S
import json
from pathlib import Path
from x33_zonal import TAB
O=Path(__file__).resolve().parent
r,z=S.symbols('r z');L2=S.Function('L2')

def deriv(f):
    # Exact derivative Li2(r)' = -log(1-r)/r.
    return S.diff(f,r).subs(S.Derivative(L2(r),r),-S.log(1-r)/r)
def HH(kind,power):
    out=0
    for jj,kk,cc in TAB[power][kind]:
        li=-S.log(1-r) if kk==1 else L2(r)
        out+=cc*r**jj*(li-sum(r**ll/S.Integer(ll)**kk for ll in range(1,4-jj)))
    return out
checks={}
for kind in ('inv','log','xlog'):
    H2=HH(kind,2);H1=HH(kind,1)
    residual=deriv(r*deriv(H2))*r-9*H2-H1
    # Li2 and log(1-r) are independent formal atoms for this coefficient check.
    residual=residual.subs({L2(r):S.Symbol('D'),S.log(1-r):S.Symbol('L')})
    checks[kind+'_exact_master_PDE']=S.cancel(residual)==0
    # All partial-fraction coefficients are even functions of z: no sqrt(b)
    # extension is needed after the prefactor sqrt(b)/z=1+sqrt(1-b).
    checks[kind+'_even_z']=all(S.cancel(c-c.subs(z,-z))==0 for _,_,c in TAB[2][kind])

# Independently link the highest-dilog coefficients to the master table.
aa,bb,hh=S.symbols('a b h')
maxdata=json.loads((O/'x33_maxweight.json').read_text())
for kind in ('inv','log','xlog'):
    coeffs={jj:cc for jj,kk,cc in TAB[2][kind] if kk==2}
    cp=coeffs[3].subs(z**2,(1-hh)/(1+hh))
    cm=coeffs[-3].subs(z**2,(1-hh)/(1+hh))
    Jfromtable=-(1+hh)*aa*(4*aa*aa-3*bb)/32*(cp/(1+hh)**3+cm*(1+hh)**3/bb**3)
    Jstored=S.sympify(maxdata['master_J'][kind],locals={'a':aa,'b':bb})
    checks[kind+'_max_dilog_coefficient']=S.cancel((Jfromtable-Jstored).subs(bb,1-hh*hh))==0

t=S.Symbol('t');raw=json.loads((O/'x33_maxweight.json').read_text());curve=json.loads((O/'x33_curve.json').read_text())
for sg,row in raw['specializations'].items():
    P=S.sympify(row['quartic']);J=S.sympify(row['J']);D=S.sympify(row['D']);b=2*t*t-2*t+1
    A=S.sympify(curve[sg]['exact_part_A']);rem=S.sympify(curve[sg]['remainder'])
    checks['curve_'+sg+'_squarefree']=S.degree(S.gcd(P,S.diff(P,t)),t)==0
    checks['curve_'+sg+'_Hermite']=S.cancel(P*S.diff(A,t)+S.diff(P,t)*A/2+rem-J)==0
    # The pole orders force every rational odd primitive to be A(t)*sqrt(P)
    # with A=N/(b^4 D^2), degree N<=10. This complete rational ansatz has no
    # solution, a proof of non-exactness over the curve function field.
    cs=S.symbols('a:11');AA=sum(cs[k]*t**k for k in range(11))/(b**4*D**2)
    coeffs=S.Poly(S.cancel(P*S.diff(AA,t)+S.diff(P,t)*AA/2-J).as_numer_denom()[0],t).all_coeffs()
    sol=S.linsolve(coeffs,cs)
    checks['curve_'+sg+'_nonexact_rational']=sol is S.EmptySet
    # Varying j: binary-quartic invariants, normalized by j=6912 I^3/(4I^3-J^2).
    pp=S.Poly(P,t);a4,a3,a2,a1,a0=pp.all_coeffs()
    invI=12*a4*a0-3*a3*a1+a2*a2
    invJ=72*a4*a2*a0+9*a3*a2*a1-27*a4*a1*a1-27*a3*a3*a0-2*a2**3
    curve[sg]['j_invariant']=str(S.factor(6912*invI**3/(4*invI**3-invJ**2)))
    checks['curve_'+sg+'_nonsingular']=4*invI**3-invJ**2!=0

u,v,sg=S.symbols('u v sigma');DD=t*t+(1-t)**2-(sg*t*u+(1-t)*v)**2
for ss in (1,-1):
    disc=S.factor(S.discriminant(t*(1-t)*DD.subs(sg,ss),t))
    checks['generic_discriminant_'+str(ss)]=S.factor(disc+4*(1-u*u)**2*(1-v*v)**2*(1-u*u-v*v))==0
    print('generic curve discriminant',ss,disc,flush=True)
(O/'x33_symbolic.json').write_text(json.dumps({'checks':checks,'curve':curve},indent=2)+'\n')
for key,val in checks.items():print(key,':',val,flush=True)
assert all(checks.values())
