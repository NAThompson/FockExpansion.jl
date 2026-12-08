"""Exact symbolic checks; no external files read."""
import sympy as S
A,B,t=S.symbols('A B t', positive=True)
a,b,d=S.sqrt(A),S.sqrt(B),S.sqrt(A+B-2*t)
Z1,Z2,lam,E=S.symbols('Z1 Z2 lam E')
def L(f):
 return 6*(S.diff(f,A)+S.diff(f,B))+4*A*S.diff(f,A,2)+4*B*S.diff(f,B,2)+(A+B)*S.diff(f,t,2)+4*t*(S.diff(f,A,t)+S.diff(f,B,t))
def simp(f): return S.simplify(S.expand(f))
def Lv(v):
 f,g=v
 return (L(f)+4*S.diff(f,A)+2*S.diff(g,t), L(g)+4*S.diff(g,B)+2*S.diff(f,t))
scalar=[(1,-Z1*a-Z2*b+lam*d/2),
(t,-(Z1*a+Z2*b)*t/2+lam*d*(A+B+10*t)/24),
(A-B,-Z1*a*(2*A/3-B)-Z2*b*(A-2*B/3)+lam*d*(A-B)/4)]
V=-Z1/a-Z2/b+lam/d
for h,f in scalar: assert simp(L(f)-2*V*h)==0
vectors=[((1,0),(-Z1*a/2-Z2*b+3*lam*d/8,lam*d/8)),((0,1),(lam*d/8,-Z1*a-Z2*b/2+3*lam*d/8))]
for h,f in vectors:
 for r,hi in zip(Lv(f),h): assert simp(r-2*V*hi)==0
# Universal one-center formula; h=h0+h1+h2, trace(h2)=6 beta.
u,v,w=S.symbols('u v w', positive=True)
# Test in physical x,y variables through all requested scalar and vector seeds.
for h,f in scalar:
 for Z,r,C in [(Z1,a,A),(Z2,b,B)]:
  f1=S.diff(f,Z).subs(lam,0)
  # Build h by degree in chosen three-dimensional coordinate.
  if h==1: h0,h1,h2,beta=1,0,0,0
  elif h==t: h0,h1,h2,beta=0,t,0,0
  elif Z==Z1: h0,h1,h2,beta=-B,0,A,1
  else: h0,h1,h2,beta=A,0,-B,-1
  f2=r*r*(h0/S.Integer(3)+h1/S.Integer(10)+h2/S.Integer(21))+S.Rational(5,42)*beta*r**4
  assert simp(L(f2)+2*f1/r)==0
cross=[a*b,a*b*t/4,S.Rational(2,3)*a*b*(A-B)]
for (h,f),f2 in zip(scalar,cross):
 source=2*(-S.diff(f,Z2).subs(lam,0)/a-S.diff(f,Z1).subs(lam,0)/b)
 assert simp(L(f2)-source)==0
for h,f in vectors:
 f2=(a*b*h[0]/2,a*b*h[1]/2)
 source=[2*(-S.diff(fi,Z2).subs(lam,0)/a-S.diff(fi,Z1).subs(lam,0)/b) for fi in f]
 for r,s in zip(Lv(f2),source): assert simp(r-s)==0
for n,(h,f) in zip([0,2,2],scalar):
 assert simp(L(-(A+B)*h/(2*(n+3)))+2*h)==0
print('PASS: all five Phi1 seeds; scalar nuclear squares; all nuclear cross terms; scalar E terms.')
pair2=[d**2/12,d**2*(A+B+6*t)/96,d**2*(A-B)/40]
for (h,f),f2 in zip(scalar,pair2): assert simp(L(f2)-2*S.diff(f,lam)/d)==0
v2=[((A/10,0),(B/3,0),(13*d**2/240,7*d**2/240)),((0,A/3),(0,B/10),(7*d**2/240,13*d**2/240))]
for (h,f),triples in zip(vectors,v2):
 for coupling,r,f2 in zip([Z1,Z2,lam],[a,b,d],triples):
  sign=1 if coupling==lam else -1
  for res,fi in zip(Lv(f2),f): assert simp(res-2*sign*S.diff(fi,coupling)/r)==0
 f2=tuple(-(A+B)*hi/8 for hi in h)
 for res,hi in zip(Lv(f2),h): assert simp(res+2*hi)==0
print('PASS: all pair squares, all vector squares, all vector E terms; full displayed table verified.')
