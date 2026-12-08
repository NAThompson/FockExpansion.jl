"""Matching order-three S->Pe lower bounds at the control samples."""
from controls import *

def family(A,B,C,dA,dB,dC,Z,radius,RL):
    delta=linear((4*A,compose(dA,dA)),(4*C,compose(dA,dC)),(B,compose(dC,dC)),(6,dA))
    h=linear((-s.Rational(1,2),delta),(-Z/radius,{zero:1}))
    j=linear((A*B-C*C,compose(dC,dC)),(-2*C,dC))
    base=[[[dC]],[[compose(dC,h)]],[[compose(dC,j)]]]
    curl=op_add(compose(scale(-2,dB),RL[0][0]),compose(dC,RL[1][0]))
    return base+[[[curl]]]

def verify(label,ops,cp):
    HS=sector('S',cp);HT=sector('Pe',cp);red=[]
    for k,D in enumerate(ops):
        D=normal_form(D,HS);R=normal_form(matmul(HT,D),HS)
        assert not R[0][0],(label,k,R)
        red.append(D)
        print(label,'operator',k,'exact identity PASS',flush=True)
    keys=[(a,m) for a in mis(3) if a[0]<=1 for m in mis(2*sum(a))]
    M=nmod_mat(len(keys),len(red),65521)
    for k,D in enumerate(red):
        for r,(a,m) in enumerate(keys):M[r,k]=taylor(D[0][0].get(a,s.Integer(0)),sum(m),65521).get(m,0)
    assert M.rank()==len(red),(label,M.rank())
    print(label,'independent exact operators',len(red),flush=True)

if __name__=='__main__':
    F=family(a,b,c,da,db,dc,2,u,rl(1,2))
    verify('Z1',F,(2,0,0,-3));verify('Z1Z2',F[:3],(2,3,0,-3))
    A=w*w;B=(a+b+2*c)/4;C=(a-b)/2
    dA=linear((s.Rational(1,4),da),(s.Rational(1,4),db),(-s.Rational(1,4),dc))
    dB=linear((1,da),(1,db),(1,dc));dC=linear((1,da),(-1,db))
    # relative_rl() outputs q,r rows; invert to Q,R rows.
    rr=relative_rl(1)
    RL=[[linear((s.Rational(1,2),rr[0][0]),(-s.Rational(1,2),rr[1][0]))],
        [op_add(rr[0][0],rr[1][0])]]
    F=family(A,B,C,dA,dB,dC,-s.Rational(1,2),w,RL)
    verify('lambda',F,(0,0,1,-3))
    print('Matching order-three control lower bounds PASS')
