"""Independent local controls and reproducibility checks, no collaborator imports."""
import independent as I
import mpmath as mp
import json
mp.mp.dps=55
q1,q2,p1,p2=I.orbitdata()[0]
t=mp.mpc('.3','.2')
def primitive(x,p,sgn):
    e=I.cross(x,p)
    return I.scale(I.cross(e,x),sgn/(I.dot(e,e)*mp.sqrt(I.dot(x,x))))
def ab(t):
    x=I.add(q1,I.scale(p1,t)); z=I.add(I.sub(q1,q2),I.scale(I.sub(p1,p2),t))
    return primitive(x,p1,-1),primitive(z,I.sub(p1,p2),1)
a,b=ab(t); x=I.add(q1,I.scale(p1,t)); z=I.add(I.sub(q1,q2),I.scale(I.sub(p1,p2),t))
for k in range(3):
    assert abs(mp.diff(lambda t:ab(t)[0][k],t)-x[k]/I.dot(x,x)**mp.mpf('1.5'))<mp.mpf('1e-50')
    assert abs(mp.diff(lambda t:ab(t)[1][k],t)+z[k]/I.dot(z,z)**mp.mpf('1.5'))<mp.mpf('1e-50')
C,Q=I.coefficients(q1,q2,p1,p2,t)
assert abs(I.dot(C,p1+p2)/mp.sqrt(Q)+mp.diff(lambda t:I.dot(*ab(t)),t))<mp.mpf('1e-50')
# Check full first-order jet identity by direct differentiation at fixed coordinates.
g=[mp.mpf(i+1)/7 for i in range(6)]; H=mp.matrix([[mp.mpf((i+1)*(j+1)+(i==j))/13 for j in range(6)] for i in range(6)])
x1=I.add(q1,I.scale(p1,t)); x2=I.add(q2,I.scale(p2,t)); zz=I.sub(x1,x2)
pbase=p1+p2

def first(P,which):
    grad=[g[i]+sum(H[i,j]*(P[j]-pbase[j]) for j in range(6)) for i in range(6)]
    if which==1: return I.dot(primitive(x1,P[:3],-1),grad[:3])
    return I.dot(primitive(zz,I.sub(P[:3],P[3:]),1),I.sub(grad[:3],grad[3:]))
d1=I.scale(zz,-1/I.dot(zz,zz)**mp.mpf('1.5'))
d1=d1+I.scale(d1,-1); d2=I.scale(x1,1/I.dot(x1,x1)**mp.mpf('1.5'))+[0]*3
rhs=mp.diff(lambda s:first(I.add(pbase,I.scale(d1,s)),1),0)+mp.diff(lambda s:first(I.add(pbase,I.scale(d2,s)),12),0)
def hab(t):
    a,b=ab(t); a=a+[0]*3; b=b+I.scale(b,-1)
    return sum(a[i]*H[i,j]*b[j] for i in range(6) for j in range(6))
assert abs(rhs-I.dot(C,g)/mp.sqrt(Q)-mp.diff(hab,t))<mp.mpf('1e-49')
print('PASS: first-order primitives, full arbitrary Hessian mixed formula, energy exact-derivative identity')
# Decoupled nuclei: each a depends only on its own p; cross directional derivatives zero.
# Hessian part is D(a1^T H a2) including arbitrary p/L dependence since forces preserve L.
print('PASS: two-nucleus control follows by disjoint momentum support (analytic)')
for name in ['periods','jet_rank']:
    d=json.loads((I.OUT/(name+'.json')).read_text())
    if name=='periods':
        for o in d['orbits']:
            assert mp.mpf(o['resolution_error'])<mp.mpf('1e-24')
            for pair in o['candidate_periods']['T']: assert abs(mp.mpc(*pair))<mp.mpf('1e-24')
        print('PASS: all 3 complex orbits converged beyond 24 digits; energy periods zero')
    else:
        assert d['False']['rank']==5 and d['True']['rank']==3
        assert all(mp.mpf(e)<mp.mpf('1e-24') for case in d.values() for e in case['errors'])
        print('PASS: fixed-invariant gradient ranks generic 5, planar 3; all rows converged beyond 24 digits')
# Direct numerical two-nucleus control for the same arbitrary Hessian.
def nucleus2(P):
    grad=[g[i]+sum(H[i,j]*(P[j]-pbase[j]) for j in range(6)) for i in range(6)]
    return I.dot(primitive(x2,P[3:],-1),grad[3:])
dn2=[0]*3+I.scale(x2,1/I.dot(x2,x2)**mp.mpf('1.5'))
rn=mp.diff(lambda s:first(I.add(pbase,I.scale(dn2,s)),1),0)+mp.diff(lambda s:nucleus2(I.add(pbase,I.scale(d2,s))),0)
def nuclear_hessian(t):
    aa=primitive(I.add(q1,I.scale(p1,t)),p1,-1)+[0]*3
    cc=[0]*3+primitive(I.add(q2,I.scale(p2,t)),p2,-1)
    return sum(aa[i]*H[i,j]*cc[j] for i in range(6) for j in range(6))
assert abs(rn-mp.diff(nuclear_hessian,t))<mp.mpf('1e-49')
print('PASS: full direct momentum differentiation of two-nucleus mixed source agrees with exact primitive')
