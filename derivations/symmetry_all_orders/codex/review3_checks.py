"""Third review: independent commutator assembly, then exact kernel verification.

No use of brute_force.template in the independent assembly. The author's CRT
routine is reused only after comparing all templates and substituting ours.
"""
import importlib.util
import itertools as it
from math import comb, prod
from pathlib import Path
import sys
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m
cert = load('certificate', ROOT / 'hi_kernel_certificate.py')
bf = cert.bf
Z = (0, 0, 0)
E = [(1,0,0), (0,1,0), (0,0,1)]
def plus(a,b): return tuple(x+y for x,y in zip(a,b))
def minus(a,b): return tuple(x-y for x,y in zip(a,b))
def indices(n):
    return [a for a in it.product(range(2), range(n+1), range(n+1)) if sum(a)<=n]
def independent_template(a):
    # Reduce [Delta-U, a d^alpha]. The a d^alpha H part is already trivial.
    t = {}
    def put(b,k,u,c):
        d=t.setdefault((b,k), {})
        d[u]=d.get(u,0)+c
    for e in E:
        put(a,plus(e,e),(),1)  # (Delta a) d^alpha
        b=plus(a,e)
        if b[0]<2:
            put(b,e,(),2)
        else:
            # d1^2 d2^a2 d3^a3 = d2^a2 d3^a3(U- d2^2-d3^2).
            g=(0,a[1],a[2])
            for j in (1,2): put(plus(g,plus(E[j],E[j])),e,(),-2)
            for d in it.product(range(1),range(a[1]+1),range(a[2]+1)):
                put(minus(g,d),e,(d,),2*comb(a[1],d[1])*comb(a[2],d[2]))
    # -[U,a d^alpha] = a sum_{0<delta<=alpha} binom(alpha,delta) U_delta d^(alpha-delta).
    for d in it.product(*(range(x+1) for x in a)):
        if d!=Z:
            put(minus(a,d),Z,(d,),prod(comb(x,y) for x,y in zip(a,d)))
    return {key:{u:c for u,c in v.items() if c} for key,v in t.items() if any(v.values())}
def mons(d):
    for i in range(d+1):
        for j in range(d-i+1): yield (i,j,d-i-j)
def fall(m,k):
    return prod(prod(range(m[i]-k[i]+1,m[i]+1)) for i in range(3))
def column(a,m,t,limits,U):
    out={}
    for (b,k),terms in t.items():
        if any(x<y for x,y in zip(m,k)): continue
        base=minus(m,k)
        for us,c in terms.items():
            assert len(us)<=1
            w={Z:1} if not us else {
                minus(v,us[0]):c0*fall(v,us[0]) for v,c0 in U.items()
                if all(x>=y for x,y in zip(v,us[0]))}
            for v,c0 in w.items():
                r=plus(base,v)
                if sum(r)<=limits[b]:
                    key=(b,r)
                    out[key]=out.get(key,0)+c*c0*fall(m,k)
    return {k:v for k,v in out.items() if v}
def main():
    from flint import fmpq_mat, nmod_mat
    expected=[161,340,615,1006,1533]
    for n,want in zip(range(2,7),expected):
        D=2*n+5
        A=indices(n); B=indices(n+1)
        T={a:independent_template(a) for a in A}
        assert all(T[a]==bf.template(a) for a in A)
        limits={b:D-2 for b in B}
        for a,t in T.items():
            for b,k in t:
                limits[b]=min(limits[b],n+5+sum(a)-sum(k))
        assert limits=={b:min(D-2,n+3+sum(b)) for b in B}
        # A nonconstant exact polynomial U exercises every derivative appearing in the templates.
        U={(0,0,0):7, (1,0,0):11, (0,n+1,0):13, (n+1,0,1):17, (1,1,n+1):19}
        count=0
        for a,t in T.items():
            for (b,k),terms in t.items():
                for us,c in terms.items():
                    if us and c:
                        assert sum(b)<=sum(a)-1 and sum(k)<=1
                        assert n+4+sum(a)-sum(k)>limits[b]
            for layer in (0,1):
                for m in mons(n+5+sum(a)-layer):
                    kin=column(a,m,t,limits,{})
                    assert kin==column(a,m,t,limits,U)
                    assert all(sum(r)-sum(b)==n+3-layer for b,r in kin)
                    assert all(tuple((b[i]+r[i])%2 for i in range(3))==
                               tuple((a[i]+m[i])%2 for i in range(3)) for b,r in kin)
                    count+=1
        # Explicit counterexample to potential independence of the ENTIRE high block.
        a=(0,1,0); m=(3,0,0)  # degree 3 > 2|alpha|, and [d2,U]=U_2.
        assert column(a,m,T[a],limits,{(0,1,0):1})!=column(a,m,T[a],limits,{})
        print(f'n={n}: independent top columns {count}; all potential terms excluded; full high block depends on U',flush=True)
        # Substitute independently derived templates into certificate. Its exact integer
        # residual checks now use independently derived columns, not the author's templates.
        original=bf.template
        bf.template=independent_template
        try: got=cert.certificate(n,log=lambda s: print(s,flush=True))
        finally: bf.template=original
        assert got==want
    # Independent direct rational check for one small kinetic block, without CRT.
    n=2; D=9; A=indices(n); B=indices(n+1)
    lim={b:min(D-2,n+3+sum(b)) for b in B}
    cols=[column(a,m,independent_template(a),lim,{}) for a in A
          for m in mons(n+5+sum(a)) if tuple((a[i]+m[i])%2 for i in range(3))==(0,0,1)]
    rows=sorted(set().union(*(set(c) for c in cols)))
    mat=[[c.get(r,0) for c in cols] for r in rows]
    assert fmpq_mat(mat).rank()==nmod_mat(mat,65521).rank()==74
    print('Independent rational block: 115 columns, rank_Q=74, nullity=41. ALL CHECKS PASS.',flush=True)
if __name__=='__main__': main()
