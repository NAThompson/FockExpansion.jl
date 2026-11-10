"""Exact purity certificates by finite Laurent moment reduction on a rectangle.
No fitting or numerical integration enters the purity proof.
"""
import sympy as S
import json
from pathlib import Path
O=Path(__file__).resolve().parent
z,w=S.symbols('z w');I=S.I;P=S.pi;G=S.Catalan;a=P/4
c=-(z/w-w/z)/(2*I);s=(z/w+w/z)/2
v=-(z*w+1/(z*w))/2;g=(z*w-1/(z*w))/(2*I)
Q=(z+1/z+w+1/w)/2
weight=4*((z*z-z**-2)/(2*I)+(w*w-w**-2)/(2*I))
Y0=4*c*c-1;Y2=(3*v*v-s*s)/2

def terms(expr):
    expr=S.expand(expr)
    dd={}
    for t in S.Add.make_args(expr):
        pd=t.as_powers_dict();k=int(pd.get(z,0));l=int(pd.get(w,0))
        dd[k,l]=dd.get((k,l),0)+t/(z**k*w**l)
    return {kl:S.simplify(t) for kl,t in dd.items() if t!=0}

def J(k):return a if k==0 else (I**k-1)/(2*I*k)
def K(k):return a*a/2 if k==0 else a*I**k/(2*I*k)+(I**k-1)/(4*k*k)
def integral(expr,f=J,h=J):return S.simplify(sum(cc*f(k)*h(l) for (k,l),cc in terms(expr).items()))
def marginal(expr,var):
    return S.expand(sum(cc*J(l)*z**k if var==0 else cc*J(k)*z**l for (k,l),cc in terms(expr).items()))

def getcoeff(expr):
    dd={}
    for term in S.Add.make_args(S.expand(expr)):
        k=int(term.as_powers_dict().get(z,0));dd[k]=dd.get(k,0)+term/z**k
    return {k:S.simplify(cc) for k,cc in dd.items() if cc!=0}

def single(expr,fn=J):
    expr=S.cancel(expr)
    den=S.denom(expr)
    # Every rational primitive here reduces to a Laurent polynomial.
    assert len(S.Add.make_args(S.expand(den)))==1, den
    return S.simplify(sum(co*fn(k) for k,co in getcoeff(S.expand(expr)).items()))

def logint(expr):
    cc=getcoeff(expr);c0=cc.pop(0,0)
    prim=sum(co*z**k/(2*I*k) for k,co in cc.items())
    prim=S.expand(prim-prim.subs(z,I))
    rational=S.cancel(prim*(z-1)/(I*(z+1)))
    integrand=S.cancel(rational/(2*I*z))
    res=S.simplify(S.limit((z+1)*integrand,z,-1))
    remainder=S.cancel(integrand-res/(z+1))
    assert len(S.Add.make_args(S.expand(S.denom(remainder))))==1
    definite=res*(-S.log(2)/2+I*P/4)
    for k,co in getcoeff(S.expand(remainder)).items():
        definite+=co*(I*P/2 if k==-1 else (I**(k+1)-1)/S.Integer(k+1))
    return S.simplify(c0*(-P*S.log(2)/4+G/2)+definite)

def Lmoment(H):
    return S.simplify(S.Rational(3,2)*S.log(2)*integral(H*weight)+logint(marginal(H*weight,0))+logint(marginal(H*weight,1)))

def Wmoment(H):
    F=getcoeff(marginal(H*weight*c*v,0)-marginal(H*weight*c*v,1))
    assert F.get(0,0)==0
    prim=sum(co*z**k/(2*I*k) for k,co in F.items())
    prim=S.expand(prim-prim.subs(z,I))
    R0=S.cancel(prim*16/((z*z-z**-2)/(2*I)))
    R1=S.cancel(prim*(-2*P)/((z+1/z)/2))
    linear=integral(H*weight*(4*v*g-4*s*c),K,J)+integral(H*weight*(4*v*g+4*s*c),J,K)
    wm=S.simplify(linear-single(R0,K)-single(R1))
    cert={'F':{str(k):str(co) for k,co in F.items()},'primitive':str(S.factor(prim)),'R0':str(S.factor(R0)),'R1':str(S.factor(R1)),'linear':str(linear),'moment':str(wm)}
    return wm,cert

if __name__=='__main__':
    norms=[integral(H*H*weight) for H in (Y0,Y2)]
    assert integral(weight)==P
    assert norms==[P,P/8]
    assert integral(Y0*Y2*weight)==0
    print('area, norms, orthogonality PASS',flush=True)
    ws=[Wmoment(H) for H in (Y0,Y2)]
    print('W moments',[x[0] for x in ws],flush=True)
    ls=[[Lmoment(H*B) for B in (Y0,Y2)] for H in (Y0,Y2)]
    print('L moments',ls,flush=True)
    A=[-(P+1)/(48*P)+s*v/8-Q*(s+3*v)/12,
       -(7*P+10)/(240*P)+7*s*v/40-Q*(13*s+21*v-6)/60,
       -(P+1)/(24*P)+s*v/12-Q*(3*s+v-2)/6,
       -S.Rational(1,40)+s*v/20-Q*(3*s-v-2)/10,
       -1/(240*P)-Q/30,
       -(3*P+4)/(24*P)+s*v/2-Q*(3*s+3*v-2)/3]
    BC=[(0,-S.Rational(1,6)),(0,-S.Rational(7,30)),(-S.Rational(1,9),-S.Rational(1,9)),(-S.Rational(1,15),-S.Rational(1,15)),(0,0),(-S.Rational(1,6),-S.Rational(2,3))]
    ww=[S.Rational(1,12),S.Rational(1,6),S.Rational(1,6),0,S.Rational(1,60),S.Rational(2,3)]
    expected=[(-(3*P+10)/(864*P),(-92-27*P+144*G)/(432*P)),
              (-(15*P+44)/(864*P),(-3280-1053*P+5040*G)/(10800*P)),
              ((-58-17*P+96*G)/(432*P),(-44-13*P+48*G)/(216*P)),
              ((-360-91*P+480*G)/(3600*P),(120+67*P+240*G)/(1800*P)),
              (-(15*P+37)/(10800*P),-(15*P+37)/(2700*P)),
              ((-22-9*P+36*G)/(108*P),(-22-9*P+36*G)/(27*P))]
    out={'measure':'du dv=4(sin(4r)+sin(4z)) dr dz; r,z in (0,pi/4)', 'area':str(P),'norms':list(map(str,norms)), 'W_certificates':[z[1] for z in ws], 'L_moments':[[str(z) for z in rr] for rr in ls], 'F_constants':[]}
    for k in range(6):
        moments=[S.simplify(integral(A[k]*H*weight)+sum(b*l for b,l in zip(BC[k],ls[j]))+ww[k]*ws[j][0]/P) for j,H in enumerate((Y0,Y2))]
        ab=[S.simplify(-mo/no) for mo,no in zip(moments,norms)]
        for xx,yy in zip(ab,expected[k]):assert S.simplify(xx-yy)==0,(k,xx,yy)
        row={'k':k+1,'raw_moments':list(map(str,moments)),'a':str(ab[0]),'b':str(ab[1]),'expected_identity':[True,True]}
        out['F_constants'].append(row)
        print('F',k+1,ab,'PASS',flush=True)
    (O/'x34_moments.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS exact purity constants for all six F; no PSLQ.',flush=True)
