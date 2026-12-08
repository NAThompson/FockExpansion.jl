"""Complete lower bounds matching the S -> P,D control counts."""
from controls import *

def angular_squared(d):
    dd=compose(d,d)
    return [[scale(-b,dd)],[linear((1,dc),(2*c,dd))],[scale(-a,dd)]]
def ll_nuclear():return angular_squared(dc)
def pp_free():return [[compose(dc,dc)],[scale(4,compose(db,dc))],[scale(4,compose(db,db))]]
def cross_free():
    return [[linear((-2*b,compose(db,dc)),(-c,compose(dc,dc)),(-2,dc))],
            [linear((2*c,compose(db,dc)),(a,compose(dc,dc)))]]
def pair_ops():
    dB=linear((1,da),(1,db),(1,dc));dC=linear((1,da),(-1,db))
    dd=compose(dC,dC)
    LL=[[linear((-b,dd),(s.Rational(1,2),dC))],[scale(2*c,dd)],
        [linear((-a,dd),(-s.Rational(1,2),dC))]]
    bb=compose(dB,dB);bc=compose(dB,dC)
    PP=[[linear((1,bb),(2,bc),(1,dd))],[linear((2,bb),(-2,dd))],[linear((1,bb),(-2,bc),(1,dd))]]
    A=w*w;B=(a+b+2*c)/4;C=(a-b)/2
    F=linear((-2*B,bc),(-C,dd),(-2,dC));G=linear((2*C,bc),(A,dd))
    cross=[[linear((1,F),(s.Rational(1,2),G))],[linear((-1,F),(s.Rational(1,2),G))]]
    return LL,PP,cross,dC

def exact_group(label,target,ops,cp):
    HS=sector('S',cp);HT=sector(target,cp);red=[]
    for name,D in ops:
        D=normal_form(D,HS)
        residual=normal_form(matmul(HT,D),HS)
        assert all(not o for row in residual for o in row),(label,name,residual)
        red.append(D)
        print(label,target,name,'exact right-ideal identity PASS',flush=True)
    # Independence of the reduced operators follows from independence of their
    # rational Taylor jets. Modular independence implies Q independence.
    keys=[(i,alpha,m) for i in range(len(HT)) for alpha in mis(2) if alpha[0]<=1 for m in mis(2*sum(alpha))]
    M=nmod_mat(len(keys),len(red),65521)
    for k,D in enumerate(red):
        for r,(i,alpha,m) in enumerate(keys):
            M[r,k]=taylor(D[i][0].get(alpha,s.Integer(0)),sum(m),65521).get(m,0)
    assert M.rank()==len(ops)
    print(label,target,'independent exact intertwiners:',len(ops),flush=True)

if __name__=='__main__':
    cp=(2,0,0,-3)
    exact_group('Z1','Po',[('p2',grad(2)),('RL1',rl(1,2)),('L1 cross p2',cross_free())],cp)
    exact_group('Z1','De',[('STF L1 L1',ll_nuclear()),('STF p2 p2',pp_free())],cp)
    exact_group('Z1Z2','De',[('STF L1 L1',ll_nuclear())],(2,3,0,-3))
    LL,PP,cross,dC=pair_ops();cp=(0,0,1,-3)
    exact_group('lambda','Po',[('COM momentum',[[op_add(grad(1)[i][0],grad(2)[i][0])] for i in range(2)]),
                             ('relative RL',relative_rl(1)),('Jrel cross Pcom',cross)],cp)
    exact_group('lambda','Pe',[('Jrel',[[dC]])],cp)
    exact_group('lambda','De',[('STF Jrel Jrel',LL),('STF Pcom Pcom',PP)],cp)
    print('Complete matching exact control lower bounds PASS')
