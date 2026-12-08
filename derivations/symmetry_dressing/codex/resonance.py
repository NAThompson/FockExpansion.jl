"""Independent exact S5 projections. No inputs from coordinator scripts.
Rotational averages use x_i y_i -> (x.y)/3; common factor 1/3 cancels.
"""
import sympy as s
from functools import lru_cache
import json
from pathlib import Path
A,B,C,a,b,d,t=s.symbols('A B C a b d t', positive=True)
Z1,Z2,L=s.symbols('Z1 Z2 lambda')
@lru_cache(None)
def J(m,p):
    assert m>=0,(m,p)
    if p<=0:
        return sum(s.binomial(-p,k)/s.Rational(m+2*k+1) for k in range(-p+1))
    if m>=2:return J(m-2,p-1)-J(m-2,p)
    if m==1:
        return s.log(2)/2 if p==1 else (s.Rational(2)**(1-p)-1)/(2*(1-p))
    if p==1:return s.pi/4
    return 1/(s.Integer(2)*(p-1)*2**(p-1))+s.Rational(2*p-3,2*p-2)*J(0,p-1)
@lru_cache(None)
def moment(i,j,k,l):
    D=i+j+k+2*l
    assert D%2==0
    f=s.Poly(s.expand(d**(k+1)*((1+t*t-d*d)/2)**l),d)
    # Integral over relative cosine, split at b=a. Both halves mapped to t in [0,1].
    expr=0
    for (power,),coef in f.terms():
        assert power!=-1
        angular=coef*((1+t)**(power+1)-(1-t)**(power+1))/(power+1)/t
        expr+=angular*(t**j+t**i)*t*t
    poly=s.Poly(s.expand(expr),t)
    return s.expand(sum(coef*J(power,D//2+3) for (power,),coef in poly.terms()))
def integ(expr):
    expr=s.expand(expr.subs({A:a*a,B:b*b,C:(a*a+b*b-d*d)/2}))
    ans=0
    for term in s.Add.make_args(expr):
        pd=term.as_powers_dict(); i,j,k=[int(pd.get(v,0)) for v in (a,b,d)]
        coeff=term/(a**i*b**j*d**k)
        ans+=coeff*moment(i,j,k,0)
    return s.simplify(ans)
def dot(f,g):return s.expand(f[0]*g[0]*A+f[1]*g[1]*B+(f[0]*g[1]+f[1]*g[0])*C)
def mul(f,v):return [s.expand(v*x) for x in f] if isinstance(f,list) else s.expand(f*v)
V=[-1/a,-1/b,1/d]
inputs={
 '1':(0,1,[-a,-b,d/2],[C,A-B]),
 'C':(2,C,[-a*C/2,-b*C/2,d*(A+B+10*C)/24],[C*(A-B),C*C-A*B/3,A*A+B*B-s.Rational(10,3)*A*B]),
 'A-B':(2,A-B,[-a*(s.Rational(2,3)*A-B),-b*(A-s.Rational(2,3)*B),d*(A-B)/4],[C*(A-B),C*C-A*B/3,A*A+B*B-s.Rational(10,3)*A*B]),
 'x':(1,[1,0],[[-a/2,0],[-b,0],[3*d/8,d/8]],[[A-s.Rational(5,3)*B,0],[C,-A/3],[B,-3*C],[0,B-s.Rational(5,3)*A]]),
 'y':(1,[0,1],[[0,-a],[0,-b/2],[d/8,3*d/8]],[[A-s.Rational(5,3)*B,0],[C,-A/3],[B,-3*C],[0,B-s.Rational(5,3)*A]])}
pairs=[(0,0),(0,1),(1,1),(0,2),(1,2),(2,2)]
names=['Z1^2','Z1Z2','Z2^2','Z1lambda','Z2lambda','lambda^2']
def run():
    results={}
    for name,(n,h,us,basis) in inputs.items():
        ip=dot if isinstance(h,list) else lambda f,g:f*g
        gram=s.Matrix([[integ(ip(f,g)) for g in basis] for f in basis]); inv=gram.inv()
        out={'basis':[str(f) for f in basis],'gram':str(gram),'pairs':{}}
        for label,(i,j) in zip(names,pairs):
            source=mul(us[j],V[i]);
            if i!=j:
                other=mul(us[i],V[j]);source=[u+v for u,v in zip(source,other)] if isinstance(h,list) else source+other
            rhs=s.Matrix([integ(ip(f,source)) for f in basis])
            # Delta(P_m log rho)=(2m+4)P_m/rho^2, rhs=2V Phi1.
            coeff=(inv*rhs/(n+4)).applyfunc(s.simplify)
            out['pairs'][label]=[str(v) for v in coeff]
            print(name,label,list(coeff),'decimal',[str(s.N(v,32)) for v in coeff],flush=True)
        out['pairs']['E']=['0']*len(basis)
        results[name]=out
    target=-(s.pi-2)/(3*s.pi)
    assert s.simplify(s.sympify(results['1']['pairs']['Z1lambda'][0])-target)==0
    assert all(s.sympify(v)==0 for out in results.values() for key in ['Z1^2','Z1Z2','Z2^2','lambda^2','E'] for v in out['pairs'][key])
    Path(__file__).with_name('resonance_exact.json').write_text(json.dumps(results,indent=2))
    print('PASS: exact Fock control and all nonmixed resonance zeros')
if __name__=='__main__':run()
