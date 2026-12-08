"""Fixed-(p,L) gradient constraints: six momentum slots, plus 3 free L slots."""
import independent as I
import mpmath as mp
import sympy as sp
import numpy as np
import json
mp.mp.dps=60
p1=list(map(mp.mpf,[2,1,1])); p2=[mp.mpf(-1),mp.mpf(2),mp.mpf('1.5')]
P1=sp.Matrix([2,1,1]); P2=sp.Matrix([-1,2,sp.Rational(3,2)])
def skew(p): return sp.Matrix([[0,-p[2],p[1]],[p[2],0,-p[0]],[-p[1],p[0],0]])
ns=(-skew(P1)).row_join(-skew(P2)).nullspace()
ns=[[mp.mpf(str(x)) if x.q==1 else mp.mpf(int(x.p))/int(x.q) for x in v] for v in ns]
res={}
for planar in [False,True]:
    rows=[]; errs=[]
    for j in range(5):
        if planar:
            a=mp.mpf(j+2)/3; b=mp.mpf(2*j+1)/7; d=mp.mpf(j*j+3)/5
            q1=I.add(I.scale(p1,a),I.scale(p2,b)); q2=I.add(I.scale(p1,b),I.scale(p2,d))
        else:
            base=[mp.mpf(1),mp.mpf(2),mp.mpf(-1),mp.mpf(2),mp.mpf(-1),mp.mpf(3)]
            coeff=[mp.mpf(j)/3,mp.mpf(j*j)/7,mp.mpf(j*j*j)/11]
            q=[base[k]+sum(coeff[l]*ns[l][k] for l in range(3)) for k in range(6)]
            q1,q2=q[:3],q[3:]
        lo,_=I.periods(q1,q2,p1,p2,1024); hi,_=I.periods(q1,q2,p1,p2,2048)
        err=max(abs(lo[a][b]-hi[a][b]) for a in range(2) for b in range(6))
        n=2048
        while err>mp.mpf('1e-30'):
            lo=hi; n*=2; hi,_=I.periods(q1,q2,p1,p2,n)
            err=max(abs(lo[a][b]-hi[a][b]) for a in range(2) for b in range(6))
            assert n<=32768
        errs.append(mp.nstr(err,8))
        rows.extend(hi)
        print('planar',planar,'sample',j,'error',mp.nstr(err,8),flush=True)
    mat=np.array([[complex(v) for v in r] for r in rows]); sv=np.linalg.svd(mat,compute_uv=False)
    rank=int(sum(sv>sv[0]*1e-10)); print('singular values',sv,'rank',rank,flush=True)
    res[str(planar)]={'singular_values':sv.tolist(),'rank':rank,'momentum_kernel_dimension':6-rank,'full_gradient_kernel_dimension':9-rank,'errors':errs,
                     'rows':[[I.encode(v) for v in r] for r in rows]}
(I.OUT/'jet_rank.json').write_text(json.dumps(res,indent=2)+'\n')
