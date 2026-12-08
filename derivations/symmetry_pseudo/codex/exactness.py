"""Exact rational Hermite test: omega=C dt/y exact iff primitive=F(t)/y, deg F<=2."""
import sympy as s
p=s.Matrix([2,1,1]); r=s.Matrix([-1,2,s.Rational(3,2)]); v=p-r
def skew(a): return s.Matrix([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]])
ns=(-skew(p)).row_join(-skew(r)).nullspace()
from pathlib import Path
t=s.symbols('t'); out=[]

def constraints(q1,q2):
    x=q1+t*p; z=q1-q2+t*v; e=q1.cross(p); m=(q1-q2).cross(v)
    de=-x.cross(z); dm=z.cross(x)
    da=-de.cross(x)/e.dot(e)+2*e.dot(de)*e.cross(x)/e.dot(e)**2
    db=dm.cross(z)/m.dot(m)-2*m.dot(dm)*m.cross(z)/m.dot(m)**2
    Q=x.dot(x); W=z.dot(z); P=s.expand(Q*W)
    assert s.degree(P,t)==4 and s.discriminant(P,t)!=0
    C=(da/W+db/Q).col_join(-db/Q)
    polys=[s.Poly(s.expand(2*Q*da[k]+2*W*db[k]),t) for k in range(3)]+[s.Poly(s.expand(-2*W*db[k]),t) for k in range(3)]
    prim=[s.Poly(s.expand(2*P*s.diff(t**j,t)-s.diff(P,t)*t**j),t) for j in range(3)]
    A=s.Matrix([[polys[j].nth(i) for j in range(6)] for i in range(6)])
    B=s.Matrix([[prim[j].nth(i) for j in range(3)] for i in range(6)])
    N=B.T.nullspace(); K=s.Matrix.vstack(*[n.T*A for n in N])
    return K
for planar in [False,True]:
    Ks=[]
    for j in range(3):
        if planar:
            a=s.Rational(j+2,3); b=s.Rational(2*j+1,7); d=s.Rational(j*j+3,5)
            q1=a*p+b*r; q2=b*p+d*r
        else:
            base=s.Matrix([1,2,-1,2,-1,3]); co=[s.Rational(j,3),s.Rational(j*j,7),s.Rational(j*j*j,11)]
            q=base+sum((co[k]*ns[k] for k in range(3)),s.zeros(6,1)); q1=q[:3,0]; q2=q[3:,0]
        K=constraints(q1,q2); Ks.append(K)
        print('planar',planar,'sample',j,'single orbit rank',K.rank(),flush=True)
    K=s.Matrix.vstack(*Ks); rk=K.rank(); print('COMBINED exact rank',rk,'nullspace',K.nullspace(),flush=True)
    assert rk==(3 if planar else 5)
    if planar:
        n=p.cross(r)
        expected=s.Matrix.hstack(p.col_join(r),n.col_join(s.zeros(3,1)),s.zeros(3,1).col_join(n))
    else: expected=p.col_join(r)
    assert K*expected==s.zeros(K.rows,expected.cols)
    _,rr=K.T.rref(); _,cc=K.rref(); D=K.extract(list(rr),list(cc)).det(); prime=1000003
    print('minor rows',rr,'columns',cc,'nonzero determinant mod',prime,int(D.p%prime)*pow(int(D.q%prime),-1,prime)%prime,flush=True)
print('PASS: exact rational cohomology ranks and predicted kernels')
