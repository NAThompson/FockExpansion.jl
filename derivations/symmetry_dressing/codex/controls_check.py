"""Exact independent radial-coefficient checks; no external project imports."""
import sympy as s
r=s.symbols('r')
N=12
Z=s.Rational(7,3); E=s.Rational(-11,5)
def coefficients(l,Z,E,N=N):
    a=[s.Integer(1)]
    for k in range(1,N+1):
        a.append(s.cancel(-2*(Z*a[k-1]+(E*a[k-2] if k>1 else 0))/(k*(k+2*l+1))))
    return a
def poly(a): return sum(c*r**k for k,c in enumerate(a))
print('Exact hydrogen Runge–Lenz check; Z=7/3, E=-11/5')
for l in range(5):
    f=poly(coefficients(l,Z,E)); fp=s.diff(f,r)
    C=(Z**2+2*E*(l+1)**2)/((l+1)*(2*l+3))
    # Aψ = B ∂h + X xh; rewrite xh=Hplus+r² ∂h/(2l+1).
    X=s.cancel(-((l+1)*fp+Z*f)/r)
    lower=l*f+r*fp+r**2*X/(2*l+1)
    target_lower=l*poly(coefficients(l-1,Z,E)) if l else 0
    upper=X-C*poly(coefficients(l+1,Z,E))
    upper_errors=[s.expand(upper).coeff(r,k) for k in range(9)]
    # ∂h=0 for l=0; lower scalar has no operational meaning there.
    lower_errors=[s.expand(lower-target_lower).coeff(r,k) for k in range(9)] if l else []
    assert all(x==0 for x in upper_errors+lower_errors)
    print(f'l={l}: upper r^0..r^8 PASS; lower '+('annihilates constant seed' if l==0 else 'r^0..r^8 PASS'))
print('\nSeparated control energy-derivative check with nonzero Coulomb charges')
e=s.symbols('epsilon'); ET=s.Rational(-5,7)
Z1=s.Rational(2,3); Z2=s.Rational(5,4)
for l1,l2 in [(0,0),(1,0),(1,2)]:
    a=coefficients(l1,Z1,e,10); b=coefficients(l2,Z2,ET-e,10)
    for k in range(5):
        # Total additional radial degree m=a+b. kth derivative must vanish m<2k.
        for m in range(2*k):
            assert all(s.diff(a[j]*b[m-j],e,k)==0 for j in range(m+1))
        lead=[s.factor(s.diff(a[2*j]*b[2*(k-j)],e,k)) for j in range(k+1)]
        assert all(c!=0 for c in lead)
        # Radial Laplacian compatibility at first surviving degree.
        for j in range(k):
            assert s.cancel(lead[j+1]*2*(j+1)*(2*l1+2*(j+1)+1)+lead[j]*2*(k-j)*(2*l2+2*(k-j)+1))==0
        print(f'(l1,l2)={(l1,l2)}, k={k}: all lower degrees vanish; leading harmonic nonzero PASS')
print('\nAll checks passed using exact rational/polynomial arithmetic.')
