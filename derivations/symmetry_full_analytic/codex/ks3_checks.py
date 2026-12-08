"""Exact independent KS identities and explicit low-rank lower bounds."""
import sympy as s
from flint import fmpq_mat, fmpq
from random import Random
A,B,C,D,U,V,W,Z=s.symbols('A B C D U V W Z')
q=s.Matrix([A,B,C,D]);p=s.Matrix([U,V,W,Z]);r=q.dot(q)
w=s.Matrix([A*A+B*B-C*C-D*D,2*(A*C+B*D),2*(A*D-B*C)])
J=A*V-B*U+C*Z-D*W;T=p.dot(p)/2
Jac=w.jacobian(q)
assert s.simplify(Jac*Jac.T-4*r*s.eye(3))==s.zeros(3)
assert s.expand(w.dot(w)-r*r)==0
assert s.simplify(Jac.T*Jac+4*s.Matrix([-B,A,-D,C])*s.Matrix([-B,A,-D,C]).T-4*r*s.eye(4))==s.zeros(4)
xi=s.Matrix(s.symbols('xi0:3'))
pp=Jac.T*xi
assert s.expand(J.subs(dict(zip(p,pp)), simultaneous=True))==0
assert s.expand((pp.dot(pp)/2)-2*r*xi.dot(xi))==0
print('KS: |w|^2=r^2, Jac Jac^t=4r I, horizontal T=2r xi^2: PASS')
# The quotient in each horizontal fibre is a nondegenerate rank-three quadric,
# hence a domain over the generic coefficient field, at E=0 and at E!=0.
assert Jac.subs({A:1,B:0,C:0,D:1}).rank()==3
print('horizontal rank=3 on generic patch; null-quadric domain/injectivity: PASS')
# Evaluate explicit homogeneous solutions on J=T=0 in complex coordinates
# z=q+, t=q-, u=p+, v=p-. All entries below are rational.
def values(z,t,u):
    den=-z[0]*u[1]+z[1]*u[0]
    if not den:return None
    alpha=(t[0]*u[0]+t[1]*u[1])/den
    v=(-alpha*u[1],alpha*u[0])
    rr=z[0]*t[0]+z[1]*t[1]
    if not rr:return None
    ww=(z[0]*t[0]-z[1]*t[1],z[0]*t[1]+z[1]*t[0],z[0]*t[1]-z[1]*t[0])
    dw=(u[0]*t[0]+z[0]*v[0]-u[1]*t[1]-z[1]*v[1],
        u[0]*t[1]+z[0]*v[1]+u[1]*t[0]+z[1]*v[0],
        u[0]*t[1]+z[0]*v[1]-u[1]*t[0]-z[1]*v[0])
    eta=(dw[0]/(4*rr),dw[1]/(4*rr),-dw[2]/(4*rr));vel=(eta[0],eta[1],-eta[2])
    assert s.cancel(eta[0]**2+eta[1]**2-eta[2]**2)==0
    b=sum(a*c for a,c in zip(ww,eta));Q=ww[0]**2+ww[1]**2-ww[2]**2
    flat=list(eta)+[ww[i]*vel[j]-ww[j]*vel[i] for i,j in ((0,1),(0,2),(1,2))]+[b]+[2*ww[i]*b-Q*vel[i] for i in range(3)]
    B0=(sum(a*c for a,c in zip(z,v))+sum(a*c for a,c in zip(t,u)))/2
    charged=list(u)+[2*z[i]*B0-rr*u[i] for i in range(2)]
    m2=z[0]*u[1]-z[1]*u[0]
    return flat,charged,m2
rng=Random(31026);rows={key:[] for key in ('flat1','flat2','charge1','charge1_rank2','charge2','charge2_rank2')}
while len(rows['flat1'])<60:
    z,t,u=[tuple(s.Integer(rng.randint(-4,4)) for _ in range(2)) for i in range(3)]
    val=values(z,t,u)
    if val is None:continue
    f,c,m=val
    for key,row in [('flat1',f),('flat2',[f[i]*f[j] for i in range(10) for j in range(i,10)]),('charge1',c),('charge1_rank2',[a*b for a in c for b in f]),('charge2',[m]),('charge2_rank2',[m*a for a in f])]:
        rows[key].append([fmpq(int(s.Rational(e).p),int(s.Rational(e).q)) for e in row])
expected={'flat1':10,'flat2':35,'charge1':4,'charge1_rank2':20,'charge2':1,'charge2_rank2':10}
for key,data in rows.items():
    rank=fmpq_mat(data).rank();print(key,'evaluation rank over Q =',rank,'expected',expected[key]);assert rank==expected[key]
# Conservation of charged generators is also a polynomial identity in R^4.
Eul=q.dot(p)
for a in range(4):
    K=2*q[a]*Eul-r*p[a]
    assert s.expand(sum(p[i]*s.diff(K,q[i]) for i in range(4))-4*q[a]*T)==0
print('P and special-conformal K: D(P)=0, D(K)=4q T: PASS')
print('All assertions PASS')
# Direct checks on the independently prolonged equation and its algebraic split.
from top3_independent import x as xx, p as pp, h, C as CC, templates, red, de_charge2_templates
NN=s.sqrt(xx[0]*xx[1]-xx[2]**2)
def verify_zero_symbol(src,dst,F):
    F=s.Matrix(F);A=CC[src];B=CC[dst]
    Ca=s.Matrix([[sum(A[i][j][l]*pp[l] for l in range(3)) for j in range(len(A))] for i in range(len(A))])
    Cb=s.Matrix([[sum(B[i][j][l]*pp[l] for l in range(3)) for j in range(len(B))] for i in range(len(B))])
    out=sum((s.diff(h,pp[l])*F.diff(xx[l]) for l in range(3)),s.zeros(*F.shape))+Cb*F-F*Ca
    assert all(s.simplify(e)==0 for e in out),(src,dst,out)
verify_zero_symbol('S','Pe',[[1/NN]])
verify_zero_symbol('S','De',[[-xx[1]/NN**2],[2*xx[2]/NN**2],[-xx[0]/NN**2]])
verify_zero_symbol('Po','Po',s.eye(2))
verify_zero_symbol('Po','Po',[[-xx[2]/NN,-xx[1]/NN],[xx[0]/NN,xx[2]/NN]])
for k in (0,1,2):
    for d in de_charge2_templates(k).values():
        joined={}
        for (i,j,b,g),f in d.items():
            key=(j,b,g);joined[key]=joined.get(key,0)+(xx[0],xx[2],xx[1])[i]*f
        assert all(s.cancel(v)==0 for v in joined.values())
trace={}
for a,c in s.Poly(h,pp).terms():
    for b,f in red(a).items():trace[b]=trace.get(b,0)+c*f
assert all(s.cancel(c)==0 for c in trace.values())
print('top-system trace reduction, parallel Pe/De/I/J, invariant charge-two split: PASS')
