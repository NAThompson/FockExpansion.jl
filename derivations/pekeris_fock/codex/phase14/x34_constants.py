"""Independent exact constant-sector extraction in the regularized word frame.
No Claude executable is imported. The frame is stated explicitly in the report.
"""
import sympy as S
import json
from pathlib import Path
O=Path(__file__).resolve().parent
sig,de,x,h,Z,PI,LG,GC,ss,v=S.symbols('sigma delta xi h Z P log2 G s v')
Lq=PI*LG/8+GC/2

def K(mm,d,s,x,hh):
    for _ in range(mm%4): d,s=-s,d
    return Z*(d*(-9*s*s+6*s*x+8*x*x-8)-hh*(5-2*x*x))/(144*PI)-Z**2*5*(x*x-1)*(d+hh)/(32*PI)

def N(mm,d,s,x,hh):
    nu=x*x-s*s if mm in (0,2) else 9*s*s+x*x-2+(-8 if mm==1 else 8)*s*hh
    return d*nu/(36*PI)

const=0
for sign in (1,-1):
    hh=sign*h
    kk=lambda mm:K(mm,de,sig,x,hh)+Z**2*N(mm,de,sig,x,hh)
    const+=4*(kk(1)-kk(-1))*Lq
    const+=LG*(Z*(7*sig*de*hh+9*sig**3+8*sig*x*x-26*sig+10*x**3-12*x)/72+Z**2*sig*(137*de*hh+64*sig**2-154*x*x+26)/288)
r1=(sig+de)/2;r2=(sig-de)/2
const+=2*Z**2/(9*PI)*(r2*(8*r2*r2+x*x-5)+r1*(8*r1*r1+x*x-5))*Lq
const+=Z*(-x*(5*x*x-6)*(LG+4*GC/PI)/72-PI*x*(1-x*x)/36+x*(91*x*x-106)/(144*PI)+(4*sig**3+4*sig**2*x-32*sig*x*x+4*sig-27*x**3+26*x)/288)
const+=Z**2*(-sig*(1-x*x)*(LG+4*GC/PI)/12+53*sig*(1-x*x)/(72*PI)+PI*(16*sig**3-4*sig*x*x-28*sig-45*x**3+45*x)/576-(503*sig**3-375*sig**2*x+384*sig*x*x-1212*sig-656*x**3+960*x)/864)
const=S.expand(const).subs(de**2,2-sig**2).expand()
raw={}
for j in (1,2):
    cj=const.coeff(Z,j).expand()
    raw[j]={'log2':S.factor(cj.coeff(LG)), 'G/pi':S.factor(cj.coeff(GC)*PI),'pi':S.factor(cj.subs({LG:0,GC:0}).coeff(PI,1))}
print('D constant source coefficients:')
for j,rows in raw.items():
    print(j,{k:str(ee) for k,ee in rows.items()})

# Basis sources: 1,v,v^2,s^2,s,1/s,sv and T1..T6; use sigma^2=1+s, xi^2=1-v.
T=[S.Integer(1),v,v*v,ss*ss,ss,1/ss,ss*v,v/ss,sig/x,sig*ss/x,2*sig*x/ss,2*sig*x**3/ss,sig*x,sig/(x*ss)]
labels=['1','v','v^2','s^2','s','1/s','sv','v/s','T1','T2','T3','T4','T5','T6']

def reduce(ee):
    ee=S.expand(ee)
    # polynomial division before substituting s,v
    numer,den=S.fraction(S.cancel(ee))
    pol=S.Poly(numer,sig,x)
    def mon(a,b):return sig**(a%2)*x**(b%2)*(1+ss)**(a//2)*(1-v)**(b//2)
    num=sum(co*mon(a,b) for (a,b),co in pol.terms())
    # denominators are simple powers here; substitute via same polynomial procedure.
    pol=S.Poly(den,sig,x)
    den=sum(co*mon(a,b) for (a,b),co in pol.terms())
    return S.cancel(num/den)

def solve_basis(ee):
    cc=S.symbols('c:'+str(len(T)))
    expr=S.together(ee-sum(c*t for c,t in zip(cc,T)))
    num=S.fraction(expr)[0]
    # enforce relations by polynomial Groebner reduction.
    gro=S.groebner([sig**2-1-ss,x**2-1+v],sig,x,ss,v,order='lex')
    num=gro.reduce(S.expand(num),auto=True)[1] if False else num
    # numerator denominator chosen common; reduce sigma and xi powers directly
    num=reduce(num)
    equations=S.Poly(S.fraction(num)[0],sig,x,ss,v).coeffs()
    ans=S.linsolve(equations,cc)
    if ans is S.EmptySet: return None
    vals=list(ans)[0]
    vals=[S.factor(z.subs({c:0 for c in cc})) for z in vals]
    residual=reduce(ee-sum(a*t for a,t in zip(vals,T)))
    assert residual==0,residual
    return {labels[i]:str(co) for i,co in enumerate(vals) if co}

out={'convention':'All nonempty regularized words vanish at zero; L(pi/4)=pi log2/8+G/2. Constants in the pure F basis are NOT split again.','D':{str(j):{k:str(e) for k,e in rows.items()} for j,rows in raw.items()},'source_basis':dict(zip(labels,map(str,T))),'inverse_rows':{}}
for name,j,mult in [('A1',1,1/x),('A2',1,2*sig/ss),('A3',2,1/x),('A4',2,2*sig/ss)]:
    out['inverse_rows'][name]={}
    for key,ee in raw[j].items():
        b=solve_basis(S.cancel(ee*mult))
        out['inverse_rows'][name][key]=b
        print(name,key,b,flush=True)
        assert b is not None
(O/'x34_constants.json').write_text(json.dumps(out,indent=2)+'\n')
