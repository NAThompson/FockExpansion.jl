"""pi_1(U), U = C^6 minus {Q1 Q2 Q12 = 0}: a generic affine 2-plane section (Zariski / Hamm-Le: same pi_1) is the
complement of three conics; check that, with the line at infinity, they form a nodal (normal crossing) curve in
P^2, so that pi_1 is abelian (Deligne-Fulton), = Z^3.  Exact over Q."""
import sympy as sp, random
random.seed(3)
s, t, w = sp.symbols('s t w')
for trial in range(3):
    x0, a, b = ([random.randint(-9, 9) for _ in range(6)] for _ in range(3))
    X = [x0[i]*w + a[i]*s + b[i]*t for i in range(6)]         # homogenised plane
    C = [sp.expand(X[0]**2+X[1]**2+X[2]**2), sp.expand(X[3]**2+X[4]**2+X[5]**2),
         sp.expand(sum((X[i]-X[i+3])**2 for i in range(3)))]
    smooth = [sp.Matrix(sp.hessian(c, (s, t, w))).det() != 0 for c in C]
    ok = all(smooth); info = []
    for i in range(3):
        for j in range(i):
            R = sp.Poly(sp.resultant(C[i], C[j], w), s, t)      # binary quartic in (s:t)
            f = sp.Poly(R.as_expr().subs(t, 1), s)
            sq = sp.gcd(f, f.diff(s)).degree() == 0 and f.degree() == 4
            # third conic and the line at infinity avoid these 4 points: resultant coprimality
            k = 3 - i - j
            R2 = sp.Poly(sp.resultant(C[i], C[k], w).subs(t, 1), s)
            trip = sp.gcd(f, R2).degree() == 0   # necessary for a triple point: common root of both resultants
            inf = sp.gcd(sp.Poly(C[i].subs({w: 0, t: 1}), s), sp.Poly(C[j].subs({w: 0, t: 1}), s)).degree() == 0
            ok &= sq and trip and inf; info.append((sq, trip, inf))
    tinf = [sp.Poly(c.subs({w: 0, t: 1}), s).discriminant() != 0 for c in C]   # transversal to the line at infinity
    ok &= all(tinf)
    print(f"plane {trial}: conics smooth {smooth}; pairwise (4 simple points, no triple point, disjoint at infinity) {info}; transversal to L_inf {tinf}; nodal: {ok}")
