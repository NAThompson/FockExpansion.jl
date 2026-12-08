"""TASK_2 independent checks: uses TASK_1 data/calculus, no coordinator imports."""
import json
from pathlib import Path
import sympy as s
from resonance import A,B,C,a,b,d,integ
def L(f):
 return 6*(s.diff(f,A)+s.diff(f,B))+4*A*s.diff(f,A,2)+4*B*s.diff(f,B,2)+(A+B)*s.diff(f,C,2)+4*C*(s.diff(f,A,C)+s.diff(f,B,C))
root=Path(__file__).parent
raw=json.loads((root/'resonance_exact.json').read_text())
x=s.symbols('x0:3'); y=s.symbols('y0:3'); z=x+y
AA=sum(v*v for v in x); BB=sum(v*v for v in y); CC=sum(u*v for u,v in zip(x,y))
z1,z2,lam,P=s.symbols('Z1 Z2 lambda P')
def parse(t):return s.sympify(t,locals={'A':A,'B':B,'C':C})
def cart(f):return s.expand(f.subs({A:AA,B:BB,C:CC}, simultaneous=True).subs(s.pi,P))
def residue(name):
 row=raw[name]; bas=[parse(t) for t in row['basis']]
 out=[0,0] if isinstance(bas[0],list) else 0
 for key,charge in [('Z1lambda',z1*lam),('Z2lambda',z2*lam)]:
  for coeff,h in zip(row['pairs'][key],bas):
   co=charge*parse(coeff)
   if isinstance(out,list):out=[u+co*v for u,v in zip(out,h)]
   else:out+=co*h
 return [cart(u) for u in out] if isinstance(out,list) else cart(out)
Q=residue('1'); Rx=residue('x'); Ry=residue('y')
def Rlin(f):return s.expand(sum(s.diff(f,x[i])*(x[i]*Rx[0]+y[i]*Rx[1])+s.diff(f,y[i])*(x[i]*Ry[0]+y[i]*Ry[1]) for i in range(3)))
alpha=s.diff(Q,x[0],y[0]); beta=s.diff(Q,x[0],2)/2
M=s.Matrix([[beta,alpha/2],[alpha/2,-beta]])
def W(i,f):
 j,k=(i+1)%3,(i+2)%3; qs=[x,y]
 return s.expand(sum(M[u,v]*(qs[u][j]*s.diff(f,qs[v][k])-qs[u][k]*s.diff(f,qs[v][j])) for u in range(2) for v in range(2)))
comm=s.factor(W(0,Rlin(x[0]))-Rlin(W(0,x[0])))
pred=-lam**2*(P-2)*(x[1]*y[2]-x[2]*y[1])*(((P-4)*(z1*z1+z2*z2)+(22*P-56)*z1*z2)*x[0]-((P+4)*z1*z1+(3*P-4)*z2*z2)*y[0])/(90*P**2)
assert s.expand(comm-pred)==0
print('PASS independent H1 W commutator:',comm,flush=True)
# SO(3) covariance reduces K test to two inputs with the same spatial index.
ks=[s.expand(8*v*Q-(AA+BB)*s.diff(Q,v)-4*Rlin(v)) for v in [x[0],y[0]]]
mons=sorted(set().union(*(set(s.Poly(f,*z).monoms()) for f in ks)))
mat=s.Matrix([[s.Poly(f,*z).coeff_monomial(m) for f in ks] for m in mons])
minors=[s.factor(mat.extract([i,j],[0,1]).det()) for i in range(mat.rows) for j in range(i) ]
nonzero=[s.cancel(v/lam**2) for v in minors if v!=0]
g=nonzero[0]
for v in nonzero[1:]:g=s.gcd(g,v)
print('K coefficient matrix shape:',mat.shape,'gcd of nonzero 2x2 minors over Q(P)[Z1,Z2]:',s.factor(g),flush=True)
# Explicit rank witnesses on axes, and projective gcd after Z1=1.
assert mat.subs({z1:1,z2:0,lam:1}).rank()==2
assert mat.subs({z1:0,z2:1,lam:1}).rank()==2
print('axis ranks: 2 2',flush=True)
projective_gcd=s.factor(s.gcd_list([v.subs(z1,1) for v in nonzero]))
assert projective_gcd==1
print('projective minors gcd:',projective_gcd,flush=True)
# independent degree-four harmonic and all three first-order corrections
h=A*A+B*B-6*A*B+8*C*C
assert s.expand(L(h))==0
mons4=[A*A,B*B,A*B,A*C,B*C,C*C]
us=[]
for rad,pot,formalrad in [(s.sqrt(A),-1/s.sqrt(A),a),(s.sqrt(B),-1/s.sqrt(B),b),(s.sqrt(A+B-2*C),1/s.sqrt(A+B-2*C),d)]:
 cs=s.symbols('c0:6'); u=rad*sum(c*m for c,m in zip(cs,mons4))
 residual=s.factor((L(u)-2*pot*h)*rad**3)
 eq=s.Poly(s.expand(residual),A,B,C).coeffs()
 sol=s.solve(eq,cs,dict=True)[0]
 u=s.expand(u.subs(sol)); assert s.simplify(L(u)-2*pot*h)==0
 us.append(s.expand((u/rad)*formalrad))
# one degree-six harmonic C*(A^2+B^2-10AB+8C^2/3)
ms6=[A**i*B**j*C**(3-i-j) for i in range(4) for j in range(4-i)]
cs=s.symbols('g0:10'); eq=s.Poly(L(sum(c*m for c,m in zip(cs,ms6))),A,B,C).coeffs()
ker=s.linear_eq_to_matrix(eq,cs)[0].nullspace(); basis=[s.expand(sum(v*m for v,m in zip(vec,ms6))) for vec in ker]
src=2*(-us[2]/a+us[0]/d-us[2]/b+us[1]/d)
gram=s.Matrix([[integ(f*g) for g in basis] for f in basis]); rhs=s.Matrix([integ(f*src) for f in basis])
co=(gram.inv()*rhs/16).applyfunc(s.simplify)
Rh=s.expand(sum(c*v for c,v in zip(co,basis)))
print('independent R2 h (Z1=Z2=1, lambda=1):',s.factor(Rh),flush=True)
print('basis:',basis,'coefficients:',list(co),flush=True)
# compare claimed psi63: psi42=(pi-2)(5pi-14)h/(180pi^2)
psi63=s.expand(Rh*(s.pi-2)*(5*s.pi-14)/(540*s.pi**2))
r12sq=A+B-2*C
br=(741*s.pi-2276)*(A*A+B*B)+(2224-714*s.pi)*(A+B)*r12sq+(3704-1218*s.pi)*A*B+(357*s.pi-1112)*r12sq**2
claimed=-(s.pi-2)*(5*s.pi-14)*2*C*br/(170100*s.pi**3)
assert s.simplify(psi63-claimed)==0
print('PASS independent psi63 agrees exactly',flush=True)
# Transmutation m=1, l=0, Z=1, normalise c0(m)=1
c0=[s.Integer(1)]
for j in range(1,5):c0.append(-2*c0[-1]/(j*(j+1)))
c1=[s.Integer(1)]
for j in range(1,5):c1.append(s.cancel((6*c0[j]-2*c1[-1])/((2+j)*(3+j))))
print('transmutation m=0:',c0,'m=1:',c1,flush=True)
print('PASS all TASK_2 independent checks',flush=True)
