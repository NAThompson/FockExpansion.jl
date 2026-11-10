"""Symbolic angular projections of chi; no spectral-chain input."""
import sympy as S
z=S.symbols('z', positive=True)
a=S.symbols('a', positive=True)
u=S.symbols('u', real=True)
v=S.symbols('v', real=True)
ss=S.symbols('s', positive=True)
P=S.pi

def moment(k):
    # Conditional v uniform in [-s,s] on each transverse S2.
    t=S.symbols('t',positive=True)
    primitive=S.integrate(-2*(1-t*t)**k,t)
    ans=(primitive.subs(t,S.sqrt(1-ss))-primitive.subs(t,S.sqrt(1+ss)))/(2*ss)
    # sin(a)=2z/(1+z^2), 0<a<pi/2.
    ans=ans.subs(ss,2*z/(1+z*z))
    return S.factor(S.powdenest(ans,force=True).subs(S.Abs(z-1),1-z))

if __name__=='__main__':
    # moments for angular projection about u=cos a
    v1=(1+z)*S.sqrt(1+z*z)/z
    moments=[]
    for k in (0,2):
        m=moment(k)
        moments.append(m)
        print('moment',k,m)
    # mean H^2=4s^4/45; <H source>=v1/3*(M2-s^2 M0/3)
    b=S.factor((v1/3*(moments[1]-(2*z/(1+z*z))**2*moments[0]/3))*45/(4*(2*z/(1+z*z))**4))
    print('source C0=',S.factor(v1*moments[0]/3))
    print('source C2=',b)
    print('f0 integrals')
    cos2=(1-6*z*z+z**4)/(1+z*z)**2
    sin2=4*z*(1-z*z)/(1+z*z)**2
    f0=-(1+z)/6
    for trig in (cos2,sin2):
        print(S.integrate(S.cancel(2/(1+z*z)*trig*f0),z))
