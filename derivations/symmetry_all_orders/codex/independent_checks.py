"""Independent symbolic checks; no imports from the author's scripts."""
import sympy as s
x,y,X,Y,u,v,U,V,Z=s.symbols('x y X Y u v U V Z')
q=[x,y,X,Y]; p=[u,v,U,V]
def dot(a,b): return sum(i*j for i,j in zip(a,b))
def wedge(a,b): return a[0]*b[1]-a[1]*b[0]
def D(f): return sum(pi*s.diff(f,qi) for pi,qi in zip(p,q))
def PB(f,g): return sum(s.diff(f,pi)*s.diff(g,qi)-s.diff(f,qi)*s.diff(g,pi) for qi,pi in zip(q,p))
def zero(f): assert s.simplify(f)==0
r=s.sqrt(x*x+y*y); ell=x*v-y*u; a=u*u+v*v
ux,uy=s.symbols('ux uy')
primitive=-Z*(x*uy-y*ux)/(ell*r)
zero(D(primitive)-Z*(x*ux+y*uy)/r**3)
print('Coulomb primitive: exact residual 0')
T=dot(p,p)/2; dil=dot(q,p); Q=x*x+y*y
# Conformal free integral D^2 on T=0; {T,D^2}=4 D T.
f=dil**2; m=4*dil
zero(PB(T,f)-m*T)
# To check identities ON T=0, reduce by T (clearing no denominators here).
def on_shell(expr):
    return s.reduced(s.expand(expr), [s.expand(2*T)], *p, *q)[1]
zero(on_shell(D(PB(f,(x*u+y*v)))-PB(f,a)-m*a))
print('Time-reparametrization identity D(Y(q1.p1))=Ya+ma: exact on T=0')
# shear span is exactly the kernel of dL in the q directions if pi != 0.
L=x*v-y*u+X*V-Y*U
M=s.Matrix([[s.diff(g,pi) for g in (a,U*U+V*V,u*U+v*V)] for pi in p])
assert M.subs({u:1,v:0,U:0,V:1}).rank()==3
assert (s.Matrix([[s.diff(L,qi) for qi in q]])*M)==s.zeros(1,3)
print('Shears: rank 3 on L=0 configuration fibres, exact kernel containment')
# Verify genuine single-Coulomb classical Runge-Lenz control (normalization explicit).
b=U*U+V*V; pi=u*V-v*U
A=[v*ell-Z*x/r,-u*ell-Z*y/r]
K=-dot([U,V],A)
h=T-Z/r
zero(PB(h,K))
zero(K-(ell*pi+Z*(x*U+y*V)/r))
print('Single-Coulomb cubic K=ell*pi+Z q1.p2/r1: exact Poisson commutator 0')
# The opposite sign fails for this normalization.
wrong=ell*pi-Z*(x*U+y*V)/r
assert s.simplify(PB(h,wrong))!=0
print('Opposite-sign control correction fails, as expected')
# Independent Hessian/shape computation with exact radicals.
z,t=s.symbols('z t');
def shape(w):
    w=list(map(s.sympify,w))
    return -z/s.sqrt((1+w[0])/2)-z/s.sqrt((1-w[0])/2)+1/s.sqrt(1-w[1])
v0=shape([0,-1,0])
for w,expected in [([s.sin(t),-s.cos(t),0],-8*z/(4*z-1)),([0,-s.cos(t),s.sin(t)],4*z/(4*z-1))]:
    zero(1-4*s.diff(shape(w),t,2).subs(t,0)/v0-expected)
print('Wannier eigenvalues: both exact symbolic residuals 0')
