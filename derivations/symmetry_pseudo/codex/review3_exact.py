"""Independent exact planar checks and Hermite obstruction, no collaborator imports."""
import sympy as s
from pathlib import Path
x=s.Matrix(s.symbols('x0:2')); z=s.Matrix(s.symbols('z0:2'))
u=s.Matrix(s.symbols('u0:2')); w=s.Matrix(s.symbols('w0:2'))
h=s.symbols('hxx hxy hyy'); H=s.Matrix([[h[0],h[1]],[h[1],h[2]]])
t=s.symbols('t'); wedge=lambda a,b:s.det(s.Matrix.hstack(a,b))
P=wedge(u,w); N=wedge(x,z); d=x-z; v=u-w
A=(w.T*H*w)[0]*(x.dot(u))/(P**2*wedge(x,u)**2) # k1 divided by i/2 and multiplied by r1
B=-((u+w).T*H*(u+w))[0]*d.dot(v)/(P**2*wedge(d,v)**2)
K=-(u.dot(H*x)+w.dot(H*z))/(N*P)
lap=(x.dot(H*x)+z.dot(H*z))/N**2
D=lambda f:sum(s.diff(f,x[i])*u[i]+s.diff(f,z[i])*w[i] for i in range(2))
# r derivatives are included explicitly after factoring out 1/r.
r1=x.dot(x); r12=d.dot(d)
rK1=sum(s.diff(K,u[i])*x[i] for i in range(2))
rK12=-sum((s.diff(K,u[i])-s.diff(K,w[i]))*d[i] for i in range(2))
identities=[D(K)-lap,w.dot(H*w)/P**2-rK1,-(u+w).dot(H*(u+w))/P**2-rK12]
# Parameterize all of planar C; identities are rational, not floating point checks.
a,b,c=s.symbols('a b c'); leaf=dict(zip(list(x)+list(z),list(a*u+c*w)+list(c*u+b*w)))
for j,e in enumerate(identities):
    assert s.cancel(e.subs(leaf, simultaneous=True))==0
    print('symbolic identity',j,'PASS',flush=True)
# M/(i/2) = U/(r1*r12^3) + W/(r12*r1^3); M dt = C dt/(P4*y).
U=-sum((s.diff(A,u[i])-s.diff(A,w[i]))*d[i] for i in range(2))
W=sum(s.diff(B,u[i])*x[i] for i in range(2))
for label,uv,wv in [('nonzero',[1,s.Rational(1,2)],[-s.Rational(2,3),s.Rational(3,4)]),('null',[1,0],[s.I*s.Rational(5,3),s.Rational(4,3)])]:
    uv=s.Matrix(uv); wv=s.Matrix(wv); blocks=[]
    for j,(av,bv,cv) in enumerate([(s.Rational(1,2),-s.Rational(1,3),s.Rational(1,5)),(-s.Rational(1,4),s.Rational(2,3),s.Rational(1,6)),(s.Rational(2,5),s.Rational(1,7),-s.Rational(1,3))]):
        xv=av*uv+cv*wv+t*uv; zv=cv*uv+bv*wv+t*wv
        sub=dict(zip(list(x)+list(z)+list(u)+list(w),list(xv)+list(zv)+list(uv)+list(wv)))
        Q=s.expand(xv.dot(xv)); R=s.expand((xv-zv).dot(xv-zv)); quart=s.expand(Q*R)
        assert s.degree(quart,t)==4 and s.discriminant(quart,t)!=0
        C=s.Poly(s.cancel((U*r1+W*r12).subs(sub,simultaneous=True)),t)
        # If exact, primitive F/y: 2 quart F' - quart' F = 2 C.
        # No finite poles of F allowed; at infinity deg F <= max(2,deg C-3).
        deg=max(2,C.degree()-3)
        prim=[s.Poly(s.expand(2*quart*s.diff(t**k,t)-s.diff(quart,t)*t**k),t) for k in range(deg+1)]
        nr=max(C.degree(),max(p.degree() for p in prim))+1
        BB=s.Matrix([[p.nth(i) for p in prim] for i in range(nr)])
        AA=s.Matrix([[s.diff(2*C.nth(i),hh) for hh in h] for i in range(nr)])
        ker=BB.T.nullspace(); block=s.Matrix.vstack(*[n.T*AA for n in ker]); blocks.append(block)
        print(label,'orbit',j,'numerator degree',C.degree(),'constraint rank',block.rank(),flush=True)
    mat=s.Matrix.vstack(*blocks)
    assert mat.rank()==3
    rr=mat.T.rref()[1]; minor=s.factor(mat.extract(list(rr[:3]),[0,1,2]).det())
    assert minor!=0
    print(label,'COMBINED RANK 3; minor =',minor,flush=True)
print('PASS: exactness on all tested orbits forces the arbitrary symbolic Hessian to vanish.')
