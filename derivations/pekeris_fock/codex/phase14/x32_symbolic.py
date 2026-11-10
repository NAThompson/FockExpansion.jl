"""Exact certificates for the auxiliary kernels and harmonic normalization.

Only SymPy's rational polynomial arithmetic is used in the kernel checks.
"""
import sympy as S
import json
from pathlib import Path

t,r,p,A=S.symbols('t r p A')
ideal=S.groebner([r*r+t-1,p*p-t-1],r,p,t,A,order='lex')
def D(f):
    return S.diff(f,t)-S.diff(f,r)/(2*r)+S.diff(f,p)/(2*p)+S.diff(f,A)/(r*p)
def zero_mod(f):
    numer=S.fraction(S.cancel(f))[0]
    return S.expand(ideal.reduce(numer)[1])==0
def L3(f):
    return -4*((1-t*t)*D(D(f))-3*t*D(f))-21*f
def L3transverse(f):
    return -4*((1-t*t)*D(D(f))-7*t*D(f)-8*f)-21*f

q=-(5*t+1)*r/12+A*(4*t*t+2*t-1)/(20*p)
b=-(7*t+10)*r/(240*p**4)+A*(4*t*t+10*t+7)/(80*p**5)
K=r*(5*t-2)/36+A*(4*t*t+2*t-1)/(60*p)
checks={
 'q_equation':zero_mod(L3(q)-(4*t*t-1)/r),
 'b_equation':zero_mod(L3transverse(b)-1/r),
 'K_equation':zero_mod(L3(K)-S.Rational(4,3)*r**3),
 'K_second_derivative':zero_mod(D(D(K))-b),
}
z=S.symbols('z',positive=True)
minus={t:z*z-1,r:S.sqrt(2-z*z),p:z,A:2*S.asin(z/S.sqrt(2))}
plus={t:1-z*z,r:z,p:S.sqrt(2-z*z),A:S.pi-2*S.asin(z/S.sqrt(2))}
for label,f,sub,value in (
 ('q_regular_minus',q,minus,23*S.sqrt(2)/60),
 ('q_regular_plus',q,plus,S.pi/(4*S.sqrt(2))),
 ('b_regular_minus',b,minus,3*S.sqrt(2)/50),
 ('b_regular_plus',b,plus,21*S.pi/(320*S.sqrt(2))),
):
    limit=S.series(f.subs(sub,simultaneous=True),z,0,1).removeO()
    checks[label]=S.simplify(limit-value)==0

u,v=S.symbols('u v')
Y0=4*u*u-1; Y2=(u*u+3*v*v-1)/2
H=u*u-(1-v*v)/3
checks['Y0_decomposition']=S.expand(Y0+(4*v*v-1)/3-4*H)==0
checks['Y2_decomposition']=S.expand(Y2-(4*v*v-1)/3-H/2)==0
def Delta(f):
    return (1-u*u)*S.diff(f,u,2)+(1-v*v)*S.diff(f,v,2)-2*u*v*S.diff(f,u,v)-3*u*S.diff(f,u)-3*v*S.diff(f,v)
checks['transverse_H_eigenvalue']=S.expand(Delta(H)+8*H)==0
F=S.Function('F')(v)
checks['transverse_operator']=S.simplify(Delta(H*F)-H*((1-v*v)*S.diff(F,v,2)-7*v*S.diff(F,v)-8*F))==0

def disk_integral(f):
    result=0
    for (i,j),coeff in S.Poly(S.expand(f),u,v).terms():
        if i%2 or j%2: continue
        a=S.Rational(i,2); b=S.Rational(j,2)
        result+=coeff*S.gamma(a+S.Rational(1,2))*S.gamma(b+S.Rational(1,2))/S.gamma(a+b+2)
    return S.simplify(result)
checks['norm_Y0']=disk_integral(Y0**2)==S.pi
checks['norm_Y2']=disk_integral(Y2**2)==S.pi/8
checks['orthogonality']=disk_integral(Y0*Y2)==0
checks['psi42_projection_Y0']=disk_integral(Y0*(1-2*(1-u*u-v*v)))==S.pi/3
checks['psi42_projection_Y2']=disk_integral(Y2*(1-2*(1-u*u-v*v)))==S.pi/6
assert all(checks.values()),checks
print(json.dumps(checks,indent=2))
