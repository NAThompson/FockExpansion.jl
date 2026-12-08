"""Independent top-symbol jet builder. No use of analytic/ktop.py.
Uses x=q1^2, y=q2^2, z=q1.q2. Rational ranks, no potential.
"""
import itertools, functools, json, time, argparse
import sympy as s
from flint import fmpq_mat, fmpq
x=s.symbols('x y z'); p=s.symbols('a b c'); base=(1,2,0)
zero=(0,0,0)
def hom(n):
    return [a for a in itertools.product(range(n+1), repeat=3) if sum(a)==n]
def mis(n):return [a for k in range(n+1) for a in hom(k)]
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def mon(v,a):return s.prod(t**i for t,i in zip(v,a))
C={
'S':[[[0,0,0]]],
'Po':[[[-2,0,0],[0,0,-1]],[[0,0,-1],[0,-2,0]]],
'Pe':[[[-2,-2,0]]],
'De':[[[-4,0,0],[0,0,-1],[0,0,0]],[[0,0,-2],[-2,-2,0],[0,0,-2]],[[0,0,0],[0,0,-1],[0,-4,0]]]
}
h=-2*x[0]*p[0]**2-2*x[1]*p[1]**2-(x[0]+x[1])*p[2]**2/2-2*x[2]*(p[0]+p[1])*p[2]
@functools.lru_cache(None)
def red(a):
    if a[0]<2:return {a:s.Integer(1)}
    out={};aa=list(a);aa[0]-=2
    for b,f in s.Poly(s.expand((h+2*x[0]*p[0]**2)/(2*x[0])),p).terms():
        for q,c in red(add(tuple(aa),b)).items():out[q]=s.cancel(out.get(q,0)+f*c)
    return {q:c for q,c in out.items() if c!=0}
def templates(src,dst,k):
    A=C[src];B=C[dst];out={}
    for i in range(len(B)):
      for j in range(len(A)):
       for a in hom(k):
        if a[0]>1:continue
        d={}
        def put(ii,jj,g,expr):
            for b,f in s.Poly(s.expand(expr),p).terms():
                for bb,c in red(b).items():
                    key=(ii,jj,bb,g);d[key]=s.cancel(d.get(key,0)+f*c)
        P=mon(p,a)
        for l in range(3):
            g=tuple(int(l==t) for t in range(3))
            put(i,j,g,s.diff(h,p[l])*P)
        put(i,j,zero,-sum(s.diff(h,x[l])*s.diff(P,p[l]) for l in range(3)))
        for ii in range(len(B)):put(ii,j,zero,sum(B[ii][i][l]*p[l] for l in range(3))*P)
        for jj in range(len(A)):put(i,jj,zero,-sum(A[j][jj][l]*p[l] for l in range(3))*P)
        out[(i,j,a)]={q:f for q,f in d.items() if f!=0}
    return out
@functools.lru_cache(None)
def tay(f,D):
    # Laurent polynomials only (division by x from trace reduction).
    out={}
    for term in s.Add.make_args(s.expand(f)):
        c,powers=term.as_coeff_Mul();pd=powers.as_powers_dict();ex=tuple(int(pd.get(t,0)) for t in x)
        assert s.cancel(powers/mon(x,ex))==1
        for a in mis(D):
            cf=c
            for e,b,n in zip(ex,base,a):
                cf*=s.binomial(e,n)*s.Integer(b)**(e-n) if b else int(e==n)
            if cf:out[a]=out.get(a,0)+cf
    return {a:c for a,c in out.items() if c}
def build(T,D):
    keys=list(T); mons=mis(D);cols=[(q,a) for q in keys for a in mons]
    rk=sorted({q[:3] for d in T.values() for q in d})
    rows={(q,a):r for r,(q,a) in enumerate((q,a) for q in rk for a in mis(D-1))}
    M=fmpq_mat(len(rows),len(cols))
    for col,(key,a) in enumerate(cols):
      for (i,j,b,g),f in T[key].items():
        if any(u<v for u,v in zip(a,g)):continue
        rem=sub(a,g);lim=D-1-sum(rem)
        if lim<0:continue
        fac=s.prod(s.factorial(u)/s.factorial(v) for u,v in zip(a,rem))
        for delta,c in tay(f,lim).items():
            row=rows[((i,j,b),add(rem,delta))]; cc=s.Rational(fac*c)
            M[row,col]+=fmpq(int(cc.p),int(cc.q))
    return M,cols

def run(src,dst,k,D):
    start=time.time();T=templates(src,dst,k);M,cols=build(T,D);r=M.rank()
    hi=[i for i,(q,a) in enumerate(cols) if sum(a)>2*k]
    H=fmpq_mat([[M[i,j] for j in hi] for i in range(M.nrows())]) if hi else None
    rh=H.rank() if hi else 0
    result=dict(source=src,target=dst,k=k,D=D,rows=M.nrows(),cols=M.ncols(),rank=r,highcols=len(hi),highrank=rh,nullity=M.ncols()-r,projected=M.ncols()-len(hi)-r+rh,seconds=round(time.time()-start,3))
    print(json.dumps(result),flush=True)
    return result
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--k',type=int,default=1);ap.add_argument('--D',type=int,default=4);ap.add_argument('--pair',default='S,Po');a=ap.parse_args();run(*a.pair.split(','),a.k,a.D)

def de_charge2_templates(k):
    """Exact algebraic splitting of S->De: remove the parallel weight-zero line.
    Remaining tensor has planar trace zero: x f0+z f1+y f2=0.
    B columns (y,0,-x), (0,y,-z) span it at y!=0.
    """
    old=templates('S','De',k);B=((x[1],0),(0,x[1]),(-x[0],-x[2]));new={}
    for ell in range(2):
      for a in hom(k):
        if a[0]>1:continue
        out={}
        def put(key,f):out[key]=s.cancel(out.get(key,0)+f)
        for i in range(3):
          for (ii,j,b,g),f in old[(i,0,a)].items():
            put((ii,j,b,g),f*B[i][ell])
            if sum(g):
                axis=g.index(1);put((ii,j,b,zero),f*s.diff(B[i][ell],x[axis]))
        new[(ell,0,a)]={key:f for key,f in out.items() if f!=0}
    return new

def run_de_charge2(k,D):
    start=time.time();T=de_charge2_templates(k);M,cols=build(T,D);r=M.rank()
    ans=dict(source='S',target='De_weight_pm2',k=k,D=D,rows=M.nrows(),cols=M.ncols(),rank=r,nullity=M.ncols()-r,seconds=round(time.time()-start,3))
    print(json.dumps(ans),flush=True);return ans
