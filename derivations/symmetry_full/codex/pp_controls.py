"""Exact complete P->P lower bounds for decoupled control rows."""
from controls import *

def eye(m):return [[{zero:s.Integer(1)} if i==j else {} for j in range(m)] for i in range(m)]
def universal(A,B,C,dA,dB,dC,Z,radius):
    I=eye(2);I1=eye(1)
    delta=linear((4*A,compose(dA,dA)),(4*C,compose(dA,dC)),(B,compose(dC,dC)),(6,dA))
    J0=linear((A*B-C*C,compose(dC,dC)),(-2*C,dC))
    H=[[linear((-s.Rational(1,2),delta),(-2,dA),(-Z/radius,I[0][0])),{}],
       [scale(-1,dC),linear((-s.Rational(1,2),delta),(-Z/radius,I[0][0]))]]
    HP=[[linear((-s.Rational(1,2),delta),(-2,dA),(-Z/radius,I[0][0]))]]
    JJ=[[linear((1,J0),(-2,{zero:1}),(-2*C,dC)),{}],
        [scale(2*A,dC),J0]]
    JJP=[[JJ[0][0]]]
    K=[[linear((-2,{zero:1}),(-C,dC)),scale(-B,dC)],
       [scale(A,dC),scale(C,dC)]]
    Cf=[[scale(-2,dB),dC]]
    Cb=[[linear((2,{zero:1}),(2*B,dB),(C,dC))],[linear((-2*C,dB),(-A,dC))]]
    return [I,K,H,JJ,matmul(Cb,Cf)],[I1,HP,JJP]

def conjugate(P,T,Ti):
    TT=[[{zero:c} if c else {} for c in row] for row in T]
    II=[[{zero:c} if c else {} for c in row] for row in Ti]
    return matmul(matmul(TT,P),II)

def verify_group(label,sectorname,ops,cp):
    HS=sector(sectorname,cp);red=[]
    for k,P in enumerate(ops):
        P=normal_form(P,HS);R=normal_form(matmul(HS,P),HS)
        assert all(not x for row in R for x in row),(label,k,R)
        red.append(P)
        print(label,sectorname,'operator',k,'exact identity PASS',flush=True)
    m=len(HS)
    keys=[(i,j,alpha,d) for i in range(m) for j in range(m) for alpha in mis(2) if alpha[0]<=1 for d in mis(2*sum(alpha))]
    M=nmod_mat(len(keys),len(red),65521)
    for col,P in enumerate(red):
        for r,(i,j,alpha,d) in enumerate(keys):
            M[r,col]=taylor(P[i][j].get(alpha,s.Integer(0)),sum(d),65521).get(d,0)
    assert M.rank()==len(red),(label,M.rank(),len(red))
    print(label,sectorname,'independent exact operators',len(red),flush=True)

if __name__=='__main__':
    Po,Pe=universal(a,b,c,da,db,dc,2,u)
    verify_group('Z1','Po',Po,(2,0,0,-3));verify_group('Z1','Pe',Pe,(2,0,0,-3))
    verify_group('Z1Z2','Po',Po[:4],(2,3,0,-3));verify_group('Z1Z2','Pe',Pe,(2,3,0,-3))
    A=w*w;B=(a+b+2*c)/4;C=(a-b)/2
    dA=linear((s.Rational(1,4),da),(s.Rational(1,4),db),(-s.Rational(1,4),dc))
    dB=linear((1,da),(1,db),(1,dc));dC=linear((1,da),(-1,db))
    Po,Pe=universal(A,B,C,dA,dB,dC,-s.Rational(1,2),w)
    T=[[1,s.Rational(1,2)],[-1,s.Rational(1,2)]];Ti=[[s.Rational(1,2),-s.Rational(1,2)],[1,1]]
    Po=[conjugate(P,T,Ti) for P in Po]
    verify_group('lambda','Po',Po,(0,0,1,-3));verify_group('lambda','Pe',Pe,(0,0,1,-3))
    print('Matching P->P control lower bounds PASS')
