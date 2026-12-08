"""Independent reduced sector formulas, Weyl algebra, and Cartesian checks."""
import sympy as s
from itertools import product
from functools import lru_cache
u,v,w=s.symbols('u v w', positive=True)
xs=(u,v,w); z1,z2,lam,energy=s.symbols('Z1 Z2 lam E')
zero=(0,0,0)
def unit(i): return tuple(int(i==j) for j in range(3))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def le(a,b): return all(x<=y for x,y in zip(a,b))
def mis(n):
    return [a for k in range(n+1) for a in product(range(k+1),repeat=3) if sum(a)==k]
def below(a): return product(*(range(k+1) for k in a))
def choose(a,b): return s.prod(s.binomial(x,y) for x,y in zip(a,b))
def deriv(f,a):
    for x,k in zip(xs,a):
        if k: f=s.diff(f,x,k)
    return f

def scalar(couplings=(z1,z2,lam,energy)):
    Z1,Z2,L,E=couplings
    return {(2,0,0):-s.Rational(1,2),(0,2,0):-s.Rational(1,2),(0,0,2):-1,
            (1,0,1):-(u*u-v*v+w*w)/(2*u*w),
            (0,1,1):-(v*v-u*u+w*w)/(2*v*w),
            (1,0,0):-1/u,(0,1,0):-1/v,(0,0,1):-2/w,
            zero:-Z1/u-Z2/v+L/w-E}

def sector(name,couplings=(z1,z2,lam,energy)):
    size={'S':1,'Po':2,'Pe':1,'De':3}[name]
    H=[[{} for j in range(size)] for i in range(size)]
    for i in range(size): H[i][i]=scalar(couplings).copy()
    def extra(i,j,axis,c):
        a=unit(axis); H[i][j][a]=s.cancel(H[i][j].get(a,0)+c)
    if name=='Po':
        extra(0,0,0,-1/u);extra(0,0,2,-1/w)
        extra(1,1,1,-1/v);extra(1,1,2,-1/w)
        extra(0,1,2,1/w);extra(1,0,2,1/w)
    if name in ('Pe','De'):
        i=0 if name=='Pe' else 1
        extra(i,i,0,-1/u);extra(i,i,1,-1/v);extra(i,i,2,-2/w)
    if name=='De':
        extra(0,0,0,-2/u);extra(0,0,2,-2/w)
        extra(2,2,1,-2/v);extra(2,2,2,-2/w)
        extra(0,1,2,1/w);extra(1,0,2,2/w)
        extra(1,2,2,2/w);extra(2,1,2,1/w)
    return H

def op_add(A,B):
    out=A.copy()
    for a,c in B.items(): out[a]=s.cancel(out.get(a,0)+c)
    return {a:c for a,c in out.items() if c!=0}
def compose(A,B):
    out={}
    for a,c in A.items():
        for b,d in B.items():
            for g in below(a):
                h=add(sub(a,g),b)
                out[h]=out.get(h,0)+c*choose(a,g)*deriv(d,g)
    return {a:s.cancel(c) for a,c in out.items() if c!=0}
def matmul(A,B):
    return [[sum_ops(compose(A[i][k],B[k][j]) for k in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]
def sum_ops(ops):
    out={}
    for op in ops:out=op_add(out,op)
    return out

def normal_form(P,H):
    """P, H are operator matrices; right division by H (monic in du^2)."""
    out=[[dict(p) for p in row] for row in P]
    m=len(H)
    for i in range(len(out)):
        while True:
            choices=[(a,j) for j in range(m) for a in out[i][j] if a[0]>=2]
            if not choices:break
            a,j=max(choices,key=lambda aj:(sum(aj[0]),aj[0]))
            c=out[i][j][a]/H[j][j][(2,0,0)]
            b=sub(a,(2,0,0))
            for k in range(m):
                term=compose({b:c},H[j][k])
                out[i][k]=op_add(out[i][k],{a:-c for a,c in term.items()})
    return out

def cartesian_checks():
    a,b,c=s.symbols('a b c')
    q=s.symbols('q0:6'); q1=s.Matrix(q[:3]);q2=s.Matrix(q[3:])
    inv={a:q1.dot(q1),b:q2.dot(q2),c:q1.dot(q2)}
    n=q1.cross(q2); I=s.eye(3)
    st=lambda x,y:(x*y.T+y*x.T)/2-I*(x.dot(y))/3
    bases={'S':[s.Matrix([1])],'Po':[q1,q2],'Pe':[n],
           'De':[s.Matrix(st(q1,q1)),s.Matrix(st(q1,q2)),s.Matrix(st(q2,q2))]}
    def L(f):
        return 4*a*s.diff(f,a,2)+4*b*s.diff(f,b,2)+(a+b)*s.diff(f,c,2)+4*c*(s.diff(f,a,c)+s.diff(f,b,c))+6*(s.diff(f,a)+s.diff(f,b))
    # Generic quadratic Taylor jet proves the differential identity, since the
    # difference has order <=2. Test all ten monomials, each input column.
    jets=[1,a,b,c,a*a,a*b,a*c,b*b,b*c,c*c]
    count=0
    for name,B in bases.items():
        for j,T in enumerate(B):
            for f in jets:
                f=s.sympify(f);fs=[s.Integer(0)]*len(B);fs[j]=f
                out=[L(h) for h in fs]
                if name=='Po':
                    out[0]+=4*s.diff(fs[0],a)+2*s.diff(fs[1],c)
                    out[1]+=4*s.diff(fs[1],b)+2*s.diff(fs[0],c)
                elif name=='Pe':out[0]+=4*s.diff(f,a)+4*s.diff(f,b)
                elif name=='De':
                    out[0]+=8*s.diff(fs[0],a)+2*s.diff(fs[1],c)
                    out[1]+=4*s.diff(fs[0],c)+4*s.diff(fs[1],a)+4*s.diff(fs[1],b)+4*s.diff(fs[2],c)
                    out[2]+=2*s.diff(fs[1],c)+8*s.diff(fs[2],b)
                actual=T*f.subs(inv)
                actual=actual.applyfunc(lambda h:sum(s.diff(h,t,2) for t in q))
                expected=sum((t*h.subs(inv) for t,h in zip(B,out)),s.zeros(*T.shape))
                assert all(s.expand(x)==0 for x in actual-expected),(name,j,f)
                count+=len(actual)
        print(name,'all Cartesian Laplacian component identities PASS',flush=True)
    # Independently check coordinate change from (a,b,c) to distances.
    f=s.Function('f')(u,v,w)
    da=lambda h:s.diff(h,u)/(2*u)+s.diff(h,w)/(2*w)
    db=lambda h:s.diff(h,v)/(2*v)+s.diff(h,w)/(2*w)
    dc=lambda h:-s.diff(h,w)/w
    aa=u*u;bb=v*v;cc=(u*u+v*v-w*w)/2
    lap=4*aa*da(da(f))+4*bb*db(db(f))+(aa+bb)*dc(dc(f))+4*cc*(da(dc(f))+db(dc(f)))+6*(da(f)+db(f))
    H=scalar((0,0,0,0))
    pred=sum(k*deriv(f,alpha) for alpha,k in H.items())
    assert s.simplify(lap+2*pred)==0
    print('distance-coordinate scalar Laplacian PASS;',count,'Cartesian component checks')

if __name__=='__main__':cartesian_checks()
