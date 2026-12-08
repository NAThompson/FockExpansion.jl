"""Exact known S -> P controls, checked in the same right normal form."""
from sectors import *
from jet_search import templates,build,taylor
from flint import nmod_mat

da={(1,0,0):1/(2*u),(0,0,1):1/(2*w)}
db={(0,1,0):1/(2*v),(0,0,1):1/(2*w)}
dc={(0,0,1):-1/w}
a=u*u;b=v*v;c=(a+b-w*w)/2

def scale(k,P):return {alpha:s.cancel(k*f) for alpha,f in P.items()}
def linear(*pairs):return sum_ops(scale(k,P) for k,P in pairs)
def grad(which):
    return [[scale(2,da)],[dc]] if which==1 else [[dc],[scale(2,db)]]
def rl(which,Z):
    A,B,F=(a,b,da) if which==1 else (b,a,db)
    P=linear((-2*c,compose(F,dc)),(-B,compose(dc,dc)),(-2,F),(-Z/(u if which==1 else v),{zero:1}))
    Q=linear((2*A,compose(F,dc)),(c,compose(dc,dc)),(1,dc))
    return [[P],[Q]] if which==1 else [[Q],[P]]
def relative_rl(L):
    dA=linear((s.Rational(1,4),da),(s.Rational(1,4),db),(-s.Rational(1,4),dc))
    dC=linear((1,da),(-1,db))
    A=w*w;B=(a+b+2*c)/4;C=(a-b)/2
    P=linear((-2*C,compose(dA,dC)),(-B,compose(dC,dC)),(-2,dA),(L/(2*w),{zero:1}))
    Q=linear((2*A,compose(dA,dC)),(C,compose(dC,dC)),(1,dC))
    return [[linear((1,P),(s.Rational(1,2),Q))],[linear((-1,P),(s.Rational(1,2),Q))]]

def check(name,target,D,cp):
    HS=sector('S',cp);HT=sector(target,cp)
    reduced=normal_form(D,HS)
    residual=normal_form(matmul(HT,reduced),HS)
    assert all(not op for row in residual for op in row),(name,residual)
    # Check Taylor columns satisfy EVERY kept equation, not just counts.
    n=max(sum(alpha) for row in reduced for op in row for alpha in op)
    T=templates(target,'S',n,cp);M,H,cols,rows=build(T,n,6 if n==1 else 8,65521)
    vec=nmod_mat(len(cols),1,65521)
    for k,((i,j,alpha),m) in enumerate(cols):
        op=reduced[i][j]
        vec[k,0]=taylor(op.get(alpha,s.Integer(0)),sum(m),65521).get(m,0)
    assert M*vec == nmod_mat(M.nrows(),1,65521),name
    assert any(int(vec[k,0]) for k in range(len(cols)))
    print(name,': exact reduced H_target D=0 mod H_S; retained jet equations PASS',flush=True)
    return reduced

if __name__=='__main__':
    for cp,label in [((2,0,0,-3),'Z1'),((2,3,0,-3),'Z1Z2')]:
        check(label+' RL1','Po',rl(1,cp[0]),cp)
        check(label+' L1','Pe',[[dc]],cp)
        if cp[1]:check(label+' RL2','Po',rl(2,cp[1]),cp)
        else:check(label+' p2','Po',grad(2),cp)
    cp=(0,0,1,-3)
    check('lambda COM momentum','Po',[[op_add(grad(1)[i][0],grad(2)[i][0])] for i in range(2)],cp)
    check('lambda relative RL','Po',relative_rl(1),cp)
    print('All mandatory named controls PASS')
