"""High precision radial quadrature check of the exact angular moment engine."""
import mpmath as mp
import sympy as s
from resonance import inputs, pairs, names, V, dot, mul, integ, moment, A,B,C,a,b,d
mp.mp.dps=65
# Independent beta-integral representation: angle integral by d substitution,
# radial integral by tanh-sinh rather than the rational antiderivative recurrence.
def numeric(expr):
    expr=s.expand(expr.subs({A:a*a,B:b*b,C:(a*a+b*b-d*d)/2}))
    total=mp.mpf('0')
    for term in s.Add.make_args(expr):
        pd=term.as_powers_dict();i,j,k=[int(pd.get(v,0)) for v in (a,b,d)]
        coeff=mp.mpf(str(term/(a**i*b**j*d**k)))
        D=i+j+k
        # angle moment integral of d^k = [(a+b)^(k+2)-|a-b|^(k+2)]/[ab(k+2)]
        f=lambda u:(u**j+u**i)*u*((1+u)**(k+2)-(1-u)**(k+2))/(k+2)/(1+u*u)**(D//2+3)
        total+=coeff*mp.quad(f,[0,mp.mpf('.5'),1])
    return total
worst=mp.mpf(0);count=0
for name,(n,h,us,basis) in inputs.items():
    ip=dot if isinstance(h,list) else lambda f,g:f*g
    for i,j in [(0,2),(1,2)]:
        source=mul(us[j],V[i]); other=mul(us[i],V[j])
        source=[u+v for u,v in zip(source,other)] if isinstance(h,list) else source+other
        for test in basis:
            expr=ip(test,source)
            val=numeric(expr);exact=mp.mpf(str(s.N(integ(expr),67)))
            error=abs(val-exact);worst=max(worst,error);count+=1
    print(name,'mixed projection quadratures verified')
print('integrals checked:',count,'worst absolute error:',mp.nstr(worst,8))
assert worst<mp.mpf('1e-60')
print('PASS')
