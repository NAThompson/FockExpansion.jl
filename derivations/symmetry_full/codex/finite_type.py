"""Exact symbol injectivity at derivative degree 2 n+1, n=0,1,2,3.

For the conformal Killing tensor symbol: p.d_q a(q,p)=0 mod p^2.
Twisting by any analytic matrix connection changes lower-order terms only.
"""
import sympy as s
from flint import fmpq_mat
from sectors import mis,add,sub,unit

def homogeneous(k):return [a for a in mis(k) if sum(a)==k]
def remainder(p):
    if p[0]<2:return {p:1}
    out={}
    for j in (1,2):
        pp=list(p);pp[0]-=2;pp[j]+=2
        for a,c in remainder(tuple(pp)).items():out[a]=out.get(a,0)-c
    return {a:c for a,c in out.items() if c}

for n in range(4):
    d=2*n+1
    inputs=[(a,m) for a in homogeneous(n) if a[0]<=1 for m in homogeneous(d)]
    outputs=[(a,m) for a in homogeneous(n+1) if a[0]<=1 for m in homogeneous(d-1)]
    rows={r:i for i,r in enumerate(outputs)}
    M=fmpq_mat(len(outputs),len(inputs))
    for col,(a,m) in enumerate(inputs):
        for j in range(3):
            if not m[j]:continue
            for p,c in remainder(add(a,unit(j))).items():
                r=rows[p,sub(m,unit(j))];M[r,col]+=m[j]*c
    rank=M.rank()
    print('n',n,'derivative degree',d,'matrix',M.nrows(),M.ncols(),'rank_Q',rank,'kernel',len(inputs)-rank,flush=True)
    assert rank==len(inputs)
print('Finite-type symbol injectivity for orders <=3 PASS')
