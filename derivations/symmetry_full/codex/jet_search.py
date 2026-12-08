"""Arbitrary analytic coefficient jets; exact finite-field right-ideal search.

No ansatz (polynomial/rational coefficients, Cartesian origin, symmetry type)
is imposed beyond the chosen triangle sector and differential-order cutoff.
"""
import argparse, itertools, time, json
from functools import lru_cache
import sympy as s
from flint import nmod_mat
from sectors import *
BASE=(2,3,4)

def templates(target,source,n,couplings):
    HT=sector(target,couplings);HS=sector(source,couplings)
    mt,ms=len(HT),len(HS)
    alphas=[a for a in mis(n) if a[0]<=1]
    @lru_cache(None)
    def nf(p,j):
        P=[[{} for _ in range(ms)]];P[0][j]={p:s.Integer(1)}
        return normal_form(P,HS)[0]
    out={}
    for k in range(mt):
        for j in range(ms):
            for a in alphas:
                key=(k,j,a);out[key]={}
                for i in range(mt):
                    for b,h in HT[i][k].items():
                        for gamma in below(b):
                            p=add(a,sub(b,gamma));factor=h*choose(b,gamma)
                            for jj,NF in enumerate(nf(p,j)):
                                for beta,f in NF.items():
                                    row=(i,jj,beta,gamma)
                                    out[key][row]=out[key].get(row,0)+factor*f
                out[key]={r:s.cancel(f) for r,f in out[key].items() if s.cancel(f)!=0}
    return out

def modq(q,p):
    q=s.Rational(q);return int(q.p)%p*pow(int(q.q)%p,-1,p)%p

@lru_cache(None)
def taylor(expr,D,p,base=BASE):
    """All coefficient expressions here are Laurent polynomials in u,v,w."""
    out={m:0 for m in mis(D)}
    for term in s.Add.make_args(s.expand(expr)):
        coeff,powers=term.as_coeff_Mul();pd=powers.as_powers_dict()
        exps=tuple(int(pd.get(x,0)) for x in xs)
        assert s.cancel(powers/s.prod(x**e for x,e in zip(xs,exps)))==1,term
        vals=[]
        for e,b in zip(exps,base):
            vals.append([modq(s.binomial(e,k)*s.Rational(b)**(e-k),p) for k in range(D+1)])
        cc=modq(coeff,p)
        for m in out:out[m]=(out[m]+cc*vals[0][m[0]]*vals[1][m[1]]*vals[2][m[2]])%p
    return {m:c for m,c in out.items() if c}

def build(T,n,D,p):
    # Safe kept Taylor degrees: t <= D-n+|beta|-2. Missing input
    # coefficients can first contribute at the next degree or later.
    rowkeys=sorted({(i,j,b) for d in T.values() for i,j,b,g in d},key=str)
    rowindex={}; row=0
    for i,j,b in rowkeys:
        for m in mis(D-n+sum(b)-2):
            rowindex[(i,j,b,m)]=row;row+=1
    cols=[];high=[]
    for key in T:
        k,j,a=key
        for m in mis(D-n+sum(a)):
            cols.append((key,m));high.append(sum(m)>2*sum(a))
    M=nmod_mat(row,len(cols),p)
    for col,(key,m) in enumerate(cols):
        for (i,j,b,g),f in T[key].items():
            if not le(g,m):continue
            ff=1
            for x,y in zip(m,g):
                for z in range(x-y+1,x+1):ff*=z
            rem=sub(m,g);degree=D-n+sum(b)-2-sum(rem)
            if degree<0:continue
            for h,c in taylor(f,degree,p).items():
                r=rowindex[(i,j,b,add(rem,h))]
                M[r,col]=(int(M[r,col])+ff*c)%p
    H=nmod_mat(row,sum(high),p);hh=0
    for c,ish in enumerate(high):
        if ish:
            for r in range(row):H[r,hh]=M[r,c]
            hh+=1
    return M,H,cols,rowindex

def run(target,source,n,D,p,couplings):
    t=time.time();T=templates(target,source,n,couplings)
    M,H,cols,rows=build(T,n,D,p)
    rank=M.rank();rh=H.rank();low=len(cols)-H.ncols()
    ans=dict(target=target,source=source,n=n,D=D,p=p,base=BASE,couplings=[str(x) for x in couplings],
             rows=M.nrows(),cols=M.ncols(),rank=rank,highcols=H.ncols(),highrank=rh,
             nullity=M.ncols()-rank,lowcols=low,projected=low-rank+rh,
             seconds=round(time.time()-t,3))
    print(json.dumps(ans),flush=True)
    return ans

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--target',default='Po');ap.add_argument('--source',default='S')
    ap.add_argument('--n',type=int,default=1);ap.add_argument('--D',type=int,default=6)
    ap.add_argument('--p',type=int,default=65521);ap.add_argument('--couplings',default='2,2,1,-3')
    a=ap.parse_args();run(a.target,a.source,a.n,a.D,a.p,tuple(s.Rational(x) for x in a.couplings.split(',')))
