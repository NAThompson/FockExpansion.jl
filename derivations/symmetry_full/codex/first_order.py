"""Exact CKV compatibility, independent of the sector search."""
import sympy as s
from itertools import combinations
x=s.symbols('x0:6'); t=s.symbols('t0:6'); b=s.symbols('b0:6'); d=s.Symbol('d')
rots=list(combinations(range(6),2)); rr=s.symbols('r0:15')
O=s.zeros(6)
for (i,j),z in zip(rots,rr):O[i,j]=z;O[j,i]=-z
X=s.Matrix(x);omega=d+2*sum(v*y for v,y in zip(b,x))
xi=s.Matrix(t)+O*X+d*X+2*sum(v*y for v,y in zip(b,x))*X-sum(y*y for y in x)*s.Matrix(b)
Qs=[sum(y*y for y in x[:3]),sum(y*y for y in x[3:]),sum((x[i]-x[i+3])**2 for i in range(3))]
params=list(t)+list(rr)+[d]+list(b)
conditions=[]
for Q in Qs:
    f=s.expand(2*omega*Q-sum(xi[i]*s.diff(Q,x[i]) for i in range(6))/2)
    conditions.append(s.Poly(f,*x).coeffs())

def solve(mask,E):
    eqs=[f for flag,cc in zip(mask,conditions) if flag for f in cc]
    if E: eqs += [d]+list(b) # rational character -2 E omega
    if not eqs:return s.eye(28)
    M,_=s.linear_eq_to_matrix(eqs,params)
    null=M.nullspace();print('mask',mask,'E',E,'CKV rank',M.rank(),'dimension',len(null),'plus constant')
    for vec in null:
        assert all(s.expand(f.subs(dict(zip(params,vec))))==0 for f in eqs)
    return null

if __name__=='__main__':
    for mask in [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1)]:
        for E in (0,1):
            N=solve(mask,E)
            if mask==(0,0,0) and E==0:print('mask',mask,'E',E,'CKV dimension 28 plus constant')
    # Verify the quantum sign and c=2 omega in dimension six.
    for i in range(6):
        assert s.expand(sum(s.diff(xi[i],y,2) for y in x)+4*s.diff(omega,x[i]))==0
        for j in range(6):
            assert s.expand(s.diff(xi[i],x[j])+s.diff(xi[j],x[i])-2*omega*int(i==j))==0
    assert s.expand(sum(s.diff(2*omega,y,2) for y in x))==0
    print('CKV equations, quantum correction c=2 omega and harmonicity PASS')
