"""Additional E=0 S-sector ball certificate; imports do not run parent mains."""
import sys
from pathlib import Path
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from certify import acb, acb_mat, fmpq as Q, dot, leaf, period, dJ, ddJ, show

p = [acb(1),acb(0),acb(0),acb(0,Q(5,3)),acb(Q(4,3)),acb(0)]
assert Q(1) - Q(25,9) + Q(16,9) == 0  # exact rational input, before enclosure
assert dot(p,p).contains(0)
print('S sector E=0: p=(1,0,0;5i/3,4/3,0); 2T=', show(dot(p,p)), flush=True)
Ks, Hs = [], []
for al,be,ga in [(Q(1,2),Q(-1,3),Q(1,5)),(Q(-1,4),Q(2,3),Q(1,6)),(Q(2,5),Q(1,7),Q(-1,3))]:
    q = leaf([acb(0)]*6,p,acb(al,Q(1,3)),acb(be),acb(ga,Q(1,4)))
    K = period(dJ,q,p)
    H = period(ddJ,q,p)
    Ks.append(K); Hs.append(H)
    print('K.p=',show(dot(K,p)),'K normal=',show(K[2]),show(K[5]),flush=True)
for label, rows in [('kicks',[[k[j] for j in [0,1,3]] for k in Ks]),('normal Hessians',Hs)]:
    det=acb_mat(rows).det()
    print(label,'det=',show(det),'contains zero:',det.contains(0),flush=True)
    assert not det.contains(0)
print('PASS: E=0 planar kick rank 3 and normal-Hessian rank 3')
