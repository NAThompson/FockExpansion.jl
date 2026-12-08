"""Independent mixed-period calculation. Run with ~/.venvs/sao/bin/python.
No imports or reads of collaborator files. Outputs JSON in this directory.
"""
import json
from pathlib import Path
import mpmath as mp
import sympy as sp
import numpy as np
OUT=Path(__file__).resolve().parent

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return [x+y for x,y in zip(a,b)]
def sub(a,b): return [x-y for x,y in zip(a,b)]
def scale(a,c): return [x*c for x in a]
def cross(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def vec(a): return [mp.mpc(str(x)) for x in a]
def roots(q,p):
    aa=dot(p,p); bb=2*dot(q,p); cc=dot(q,q)
    return [(-bb+mp.sqrt(bb*bb-4*aa*cc))/(2*aa),(-bb-mp.sqrt(bb*bb-4*aa*cc))/(2*aa)]
def coefficients(q1,q2,p1,p2,t):
    x=add(q1,scale(p1,t)); z=add(sub(q1,q2),scale(sub(p1,p2),t))
    ell=cross(q1,p1); m=cross(sub(q1,q2),sub(p1,p2))
    ee=dot(ell,ell); mm=dot(m,m)
    de=scale(cross(x,z),-1); dm=cross(z,x)
    da=add(scale(cross(de,x),-1/ee),scale(cross(ell,x),2*dot(ell,de)/ee**2))
    db=sub(scale(cross(dm,z),1/mm),scale(cross(m,z),2*dot(m,dm)/mm**2))
    Q1=dot(x,x); Q12=dot(z,z)
    return [da[i]/Q12+db[i]/Q1 for i in range(3)]+[-db[i]/Q1 for i in range(3)], Q1*Q12

def periods(q1,q2,p1,p2,n):
    rr=roots(q1,p1)+roots(sub(q1,q2),sub(p1,p2)); results=[]; shapes=[]
    for pair in [(0,1),(0,2)]:
        a,b=[rr[i] for i in pair]; c=(a+b)/2; h=(a-b)/2; eps=mp.mpf('.5')
        while any((mp.re((r-c)/h)**2/mp.mpf("1.2")**2+mp.im((r-c)/h)**2/eps**2)<1 for i,r in enumerate(rr) if i not in pair): eps/=2
        acc=[mp.mpc(0) for _ in range(6)]; prev=None; first=None
        for j in range(n):
            th=2*mp.pi*(mp.mpf(j)+mp.mpf('.37'))/n
            t=c+h*(mp.mpf("1.2")*mp.cos(th)+1j*eps*mp.sin(th)); dt=h*(-mp.mpf("1.2")*mp.sin(th)+1j*eps*mp.cos(th))
            C,Q=coefficients(q1,q2,p1,p2,t); y=mp.sqrt(Q)
            if prev is not None and abs(y-prev)>abs(-y-prev): y=-y
            if first is None: first=y
            prev=y
            for k in range(6): acc[k]+=C[k]*dt/y
        assert abs(prev-first)<abs(prev+first), 'Nonclosed sheet or insufficient resolution'
        results.append([v*2*mp.pi/n for v in acc]); shapes.append([pair,mp.nstr(eps,8)])
    return results,shapes

def candidates(p1,p2,L):
    pp=sp.symbols('p0:6'); ll=sp.symbols('L0:3'); a=sp.Matrix(pp[:3]); b=sp.Matrix(pp[3:]); l=sp.Matrix(ll)
    fs={'p1_x':a[0], 'p1_squared':a.dot(a), 'p1_dot_p2':a.dot(b),
        'normal_z':a.cross(b)[2]/sp.sqrt(a.cross(b).dot(a.cross(b))),
        'Lz_p1x':ll[2]*a[0], 'p1_cross_L_x':a.cross(l)[0],
        'L_z':ll[2], 'L_norm':sp.sqrt(l.dot(l)), 'T':(a.dot(a)+b.dot(b))/2}
    vals=p1+p2+L
    return {name:[mp.mpc(sp.N(sp.diff(f,p).subs(dict(zip(pp+ll,vals))),mp.mp.dps)) for p in pp] for name,f in fs.items()}

def encode(z): return [mp.nstr(mp.re(z),45),mp.nstr(mp.im(z),45)]
def orbitdata():
    # Rational real parts with imaginary coordinate shifts: genuinely complex orbits.
    return [([1+mp.j/7,2,-1],[2,-1+mp.j/5,3],[2,1,1],[-1,2,mp.mpf('1.5')]),
            ([2,-1,3+mp.j/9],[-1,3+mp.j/8,1],[1,-2,3],[2,1,-1]),
            ([-1,2+mp.j/6,2],[3+mp.j/11,1,-2],[3,1,-2],[1,-2,2])]

def main():
    mp.mp.dps=65; data={'precision':65,'orbits':[]}
    for idx,(q1,q2,p1,p2) in enumerate(orbitdata()):
        q1,q2,p1,p2=map(lambda x:[mp.mpc(v) for v in x],(q1,q2,p1,p2))
        low,_=periods(q1,q2,p1,p2,1024); high,shapes=periods(q1,q2,p1,p2,2048)
        err=max(abs(low[j][k]-high[j][k]) for j in range(2) for k in range(6))
        L=add(cross(q1,p1),cross(q2,p2)); gs=candidates(p1,p2,L)
        entry={'q1':list(map(encode,q1)),'q2':list(map(encode,q2)), 'p1':list(map(encode,p1)), 'p2':list(map(encode,p2)),
               'cycles':shapes,'coefficient_periods':[[encode(z) for z in row] for row in high], 'resolution_error':mp.nstr(err,8),
               'candidate_periods':{name:[encode(dot(row,g)) for row in high] for name,g in gs.items()}}
        data['orbits'].append(entry)
        print('orbit',idx+1,'error',mp.nstr(err,8),flush=True)
        for name,g in gs.items(): print(name,*[mp.nstr(dot(row,g),25) for row in high],flush=True)
    (OUT/'periods.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__': main()
