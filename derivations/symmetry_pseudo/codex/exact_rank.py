"""Exact rational witnesses for residue constraints (common sqrt omitted)."""
import sympy as s
from pathlib import Path
p=s.Matrix([2,1,1]); r=s.Matrix([-1,2,s.Rational(3,2)]); v=p-r

def skew(a): return s.Matrix([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]])
ns=(-skew(p)).row_join(-skew(r)).nullspace()
def row(x,w):
    z=x-w; e=x.cross(p); m=z.cross(v); de=-p.cross(v); dm=v.cross(p)
    da=-de.cross(p)/e.dot(e)+2*e.dot(de)*e.cross(p)/e.dot(e)**2
    db=dm.cross(v)/m.dot(m)-2*m.dot(dm)*m.cross(v)/m.dot(m)**2
    return (da/v.dot(v)+db/p.dot(p)).col_join(-db/p.dot(p)).T
for planar in [False,True]:
    rows=[]
    for j in range(1,9):
        if planar:
            a=s.Rational(j+2,3); b=s.Rational(2*j+1,7); d=s.Rational(j*j+3,5)
            x=a*p+b*r; w=b*p+d*r
        else:
            base=s.Matrix([1,2,-1,2,-1,3]); co=[s.Rational(j,3),s.Rational(j*j,7),s.Rational(j*j*j,11)]
            q=base+sum((co[k]*ns[k] for k in range(3)),s.zeros(6,1)); x=q[:3,0]; w=q[3:,0]
        rows.append(row(x,w))
    M=s.Matrix.vstack(*rows)
    assert M.rank()==(2 if planar else 4)
    print('planar',planar,'exact residue rank',M.rank(),'nullspace',M.nullspace())
    # compact certificate: determinant modulo prime on independent columns and rows.
    _,piv=M.T.rref(); _,cols=M.rref(); minor=M.extract(list(piv),list(cols))
    print('independent rows',piv,'columns',cols)
    D=minor.det(); print('minor determinant nonzero',D!=0)
    prime=1000003
    print('det mod',prime, int(D.p%prime)*pow(int(D.q%prime),-1,prime)%prime)
