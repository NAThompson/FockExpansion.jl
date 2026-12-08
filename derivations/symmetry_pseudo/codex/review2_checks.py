"""Independent TASK_2 checks. Run from any directory; no parent output is written.

The normal first jets z1=L.p2/P, z2=-L.p1/P give the b coefficients
directly. No sector.py code is imported. periods.py supplies only quadrature
and the scalar period integrand J for the final comparison.
"""
import sys
from pathlib import Path
import sympy as s
import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from periods import Q1, Q2, P1, P2, QS, PS, R1, R12, J, dq, lam, integrate, leaf_point

pi = P1.cross(P2)
P = s.sqrt(pi.dot(pi))
n = pi / P
eps = [n.cross(P2), -n.cross(P1)]
axes = [s.eye(3)[:, i] for i in range(3)]
H11, H12, H22 = s.symbols('H11 H12 H22')

def X(f, i):
    return sum((axes[i].cross(p))[k] * s.diff(f, p[k])
               for p in [P1, P2] for k in range(3))

def values(p1, p2):
    return dict(zip(PS, list(map(s.Rational, p1 + p2))))

def run():
    points = [values([2, 1, 1], [-1, 2, s.Rational(3, 2)]),
              values([1, -2, 3], [2, 1, -1])]
    F = n[0] * n[1]
    def hf(u, v):
        return u[0]*v[1] + u[1]*v[0] - 2*F*u.dot(v)
    A = [sum(s.diff(F, p[k])*n[k] for k in range(3)) for p in [P1, P2]]
    b = ((A[0]*H11+A[1]*H12)*P2-(A[0]*H12+A[1]*H22)*P1)/P
    div = sum(X(b[i], i) for i in range(3))
    pred = -(H11*hf(eps[0], eps[0])+2*H12*hf(eps[0], eps[1])+H22*hf(eps[1], eps[1]))/P**2
    print('F = n_x n_y: independent normal-jet/divergence check')
    for j, pt in enumerate(points):
        for h in [(1,0,0), (0,1,0), (0,0,1)]:
            sub = pt | dict(zip([H11,H12,H22], h))
            err = s.simplify((div-pred).subs(sub))
            assert err == 0, err
        print(' rational momentum sample', j, ': all three H coefficients agree EXACTLY')

    # Direct reduced mixed transport, derived from the first-order normal jets.
    ell = Q1.cross(P1); qr = Q1-Q2; vr = P1-P2; m = qr.cross(vr)
    k1 = s.I/2 * hf(eps[0],eps[0])*Q1.dot(P1)/(P**2*ell.dot(ell)*R1)
    e12 = eps[0]-eps[1]
    k12 = -s.I/2 * hf(e12,e12)*qr.dot(vr)/(P**2*m.dot(m)*R12)
    # Free reduction F(n_p) = F(n_q) + kappa_F + O(hbar^2).
    # This follows from the normal jet of F(n_q)-F(n_p), independently
    # of either Coulomb primitive.
    N = n.dot(Q1.cross(Q2))
    kappa = s.I/(2*N*P)*(-hf(eps[0],n.cross(Q2))+hf(eps[1],n.cross(Q1)))
    D = lambda f: sum(PS[i]*dq(f,i) for i in range(6))
    res1 = D(k1)-sum(s.diff(kappa,P1[i])*Q1[i] for i in range(3))/R1**3
    res12 = D(k12)+sum((s.diff(kappa,P1[i])-s.diff(kappa,P2[i]))*qr[i] for i in range(3))/R12**3
    f_res = [lam(res1),lam(res12)]
    source = -sum((s.diff(k1,P1[i])-s.diff(k1,P2[i]))*qr[i] for i in range(3))/R12**3
    source += sum(s.diff(k12,P1[i])*Q1[i] for i in range(3))/R1**3
    fsource = lam(source)
    # Arbitrary oriented plane: the xy harmonic has a nonzero tangent Hessian.
    p = np.array([2.,1.,1.,-1.,2.,1.5], complex)
    nv = np.cross(p[:3],p[3:]); pv = np.sqrt(nv@nv); nv /= pv
    ev = [np.cross(nv,p[3:]),-np.cross(nv,p[:3])]
    fval = nv[0]*nv[1]
    hh = np.array([[u[0]*v[1]+u[1]*v[0]-2*fval*(u@v) for v in ev] for u in ev])
    # n-direction Hessians of J, not coordinate-z Hessians.
    hfuncs = []
    for j,k in [(0,0),(0,1),(1,1)]:
        expr = sum(nv[a]*nv[b]*dq(dq(J,3*j+a),3*k+b) for a in range(3) for b in range(3))
        hfuncs.append(lam(expr))
    print('Direct reduced mixed transport vs scalar-period Hessian:')
    for j, pars in enumerate([(0.5+0.3j,-0.3,0.2+0.25j),(-0.25+0.3j,0.67,0.17+0.25j),(0.4+0.3j,0.14,-0.33+0.25j)]):
        q = leaf_point(np.zeros(6,complex),p,*pars)
        args = list(q)+list(p)+[np.sqrt(q[:3]@q[:3]),np.sqrt((q[:3]-q[3:])@(q[:3]-q[3:]))]
        residuals = [abs(complex(f(*args))) for f in f_res]
        assert max(residuals) < 1e-9, residuals
        actual = integrate([fsource],q,p,n=2400)[0]
        H = integrate(hfuncs,q,p,n=2400)
        predicted = .5j*(H[0]*hh[0,0]+2*H[1]*hh[0,1]+H[2]*hh[1,1])/pv**2
        actual2 = integrate([fsource],q,p,n=4800)[0]
        err = abs(actual-predicted)
        assert err < 1e-8*max(1,abs(actual)), (actual,predicted)
        assert abs(actual-actual2) < 1e-8*max(1,abs(actual))
        print(f' orbit {j}: first-transport residuals={residuals}; period={actual:.12g}; predicted={predicted:.12g}; error={err:.3e}; doubling={abs(actual-actual2):.3e}')
    print('PASS: quadratic harmonic, exact divergence coefficients and three direct transport periods')

if __name__ == '__main__':
    run()
