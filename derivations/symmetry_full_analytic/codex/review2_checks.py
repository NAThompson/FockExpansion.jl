"""Targeted exact checks for REVIEW_2; these are not all-order certificates."""
import sympy as s


def spin(j):
    d = 2 * j + 1
    e, f = s.zeros(d), s.zeros(d)
    for i in range(d - 1):
        m = j - i - 1
        a = s.sqrt((j - m) * (j + m + 1))
        e[i, i + 1] = a
        f[i + 1, i] = a
    return e, f


# The general formula follows from Vandermonde's identity, as explained
# in the review. Check it independently against matrices, beyond k=6.
cas = s.symbols('C')
for k in range(11):
    zk = s.factor(s.factorial(k)**2 / s.factorial(2*k + 1)
                  * s.prod(4*cas + 1 - a*a for a in range(1, k + 1)))
    assert s.Poly(zk, cas).degree() == k
    for j in range(0, 9):
        e, f = spin(j)
        tr = (f**k * e**k).trace() / (2*j + 1)
        assert s.simplify(zk.subs(cas, j*(j+1)) - tr) == 0
        assert (tr > 0) == (2*j >= k)
    print(f'PASS central projection trace, k={k}: {zk}')

# A genuinely small-O form: d(x/r), unlike the log example in the
# author's script, has no additional polar divisor y^2+z^2=0.
x, y, z, u = s.symbols('x y z u')
r = s.sqrt(x*x + y*y + z*z)
coords = (x, y, z)
c0 = x/r
beta = [s.simplify(s.diff(c0, a)) for a in coords]
assert s.simplify(sum(a*b for a, b in zip(coords, beta))) == 0
g = r**3 + x/r**2
pieces = [(3, r**3), (-1, x/r**2)]
reconstructed = 0
for weight, primitive in pieces:
    contraction = s.simplify(sum(a*s.diff(primitive, a) for a in coords))
    assert s.simplify(contraction/weight - primitive) == 0
    reconstructed += contraction/weight
assert s.simplify(reconstructed - g) == 0
print('PASS finite graded small-O example: every nonzero-weight term is algebraically exact')

# A complex zero-energy direction with all three Coulomb quadrics nonzero.
p1, p2 = s.Matrix([1, 1, 0]), s.Matrix([1, 0, s.I*s.sqrt(3)])
assert s.simplify(p1.dot(p1) + p2.dot(p2)) == 0
qvals = [s.simplify(p1.dot(p1)), s.simplify(p2.dot(p2)),
         s.simplify((p1-p2).dot(p1-p2))]
assert all(a != 0 for a in qvals)
q1 = s.Matrix([2, 3, 4])
radial = p1 + u*q1
cpull = radial[0]/s.sqrt(radial.dot(radial))
# u=1/t: t*d/dt c(q+tp) = -u*d/du c(p+u*q).
assert s.simplify((-u*s.diff(cpull, u)).subs(u, 0)) == 0
# t*d/dt log r(q+tp) = 1 - u*d/du log r(p+u*q).
logpull = 1 - u*radial.dot(q1)/radial.dot(radial)
assert logpull.subs(u, 0) == 1
print(f'PASS E=0 direction: (Q1,Q2,Q12)={qvals}, odd exact form residue 0, dlog(r1) coefficient 1')

# Check the extra polar divisor in the author's illustrative logarithm.
blog = s.log((x+r)/s.sqrt(y*y+z*z))
assert s.simplify(s.diff(blog, y) + x*y/(r*(y*y+z*z))) == 0
print('PASS author odd logarithm has extra poles y^2+z^2=0; it is not a small-O example')

# Regular singular + finite algebraic monodromy does not keep a section
# in the starting field C(z). Its square root becomes fixed on a cover.
root = s.sqrt(z)
assert s.simplify(s.diff(root, z) - root/(2*z)) == 0
assert s.simplify(root**2-z) == 0
print('PASS field-control example: sigma=sqrt(z), sigma prime=sigma/(2z), algebraic but not rational')
print('ALL PASS (targeted checks only)')
