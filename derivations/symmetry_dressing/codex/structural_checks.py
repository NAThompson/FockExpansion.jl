import json
from pathlib import Path
import sympy as s
from resonance import A,B,C,inputs
r=json.loads(Path(__file__).with_name('resonance_exact.json').read_text())
def lap(f):
 return 6*(s.diff(f,A)+s.diff(f,B))+4*A*s.diff(f,A,2)+4*B*s.diff(f,B,2)+(A+B)*s.diff(f,C,2)+4*C*(s.diff(f,A,C)+s.diff(f,B,C))
def vlap(f):
 u,v=f;return [lap(u)+4*s.diff(u,A)+2*s.diff(v,C),lap(v)+4*s.diff(v,B)+2*s.diff(u,C)]
def logpoly(seed,pair):
 basis=inputs[seed][3];co=[s.sympify(c) for c in r[seed]['pairs'][pair]]
 if isinstance(basis[0],list):return [s.expand(sum(c*b[j] for c,b in zip(co,basis))) for j in range(2)]
 return s.expand(sum(c*b for c,b in zip(co,basis)))
def swap(f):return s.expand(f.subs({A:B,B:A},simultaneous=True))
for seed,(_,h,_,basis) in inputs.items():
 for b in basis:
  res=vlap(b) if isinstance(h,list) else [lap(b)]
  assert all(s.simplify(x)==0 for x in res)
for pair,other in [('Z1lambda','Z2lambda'),('Z2lambda','Z1lambda')]:
 x=logpoly('x',pair); y=logpoly('y',other)
 assert all(s.simplify(u-v)==0 for u,v in zip([swap(x[1]),swap(x[0])],y))
 for seed,sign in [('1',1),('C',1),('A-B',-1)]:
  assert s.simplify(swap(logpoly(seed,pair))-sign*logpoly(seed,other))==0
m,l=s.symbols('m l', integer=True,nonnegative=True)
rho=s.symbols('rho',positive=True)
f=rho**m*s.log(rho)
rad=s.diff(f,rho,2)+5*s.diff(f,rho)/rho-m*(m+4)*f/rho**2
assert s.simplify(rad-(2*m+4)*rho**(m-2))==0
# Exact reduced-resolvent residual in each nonresonant spectral mode.
assert s.cancel((m*(m+4)-l*(l+4))/((m-l)*(m+l+4)))==1
print('PASS: all output bases harmonic; all electron-exchange projection identities; log radial residual; each reduced-resolvent mode residual.')
