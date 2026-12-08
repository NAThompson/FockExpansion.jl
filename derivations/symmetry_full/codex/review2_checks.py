"""Small exact checks for REVIEW_2.md. No imports from Claude's programs.

Run from the repository root with ~/.venvs/sao/bin/python.
These are checks of specified proof steps, not an all-order certificate.
"""
import itertools

import sympy as s


def zero_matrix(m):
    return all(s.cancel(x) == 0 for x in m)


def radical_orbits():
    t = s.Symbol("t")
    q1, q2 = s.Matrix([1, 4, 2]), s.Matrix([3, 1, 5])
    p1 = s.Matrix([1, 2, 3])
    for name, p2 in [("E=14", s.Matrix([3, 2, 1])),
                     ("E=0", s.I * s.Matrix([3, 2, 1]))]:
        x, y = q1 + t * p1, q2 + t * p2
        polys = [s.expand(x.dot(x)), s.expand(y.dot(y)),
                 s.expand((x-y).dot(x-y)), s.expand(x.dot(x)+y.dot(y)),
                 s.expand(x.cross(y).dot(x.cross(y)))]
        for f in polys:
            assert s.degree(s.gcd(f, s.diff(f, t)), t) == 0
        for f, g in itertools.combinations(polys, 2):
            assert s.degree(s.gcd(f, g), t) == 0
        print("Full-space radical orbit", name, "degrees =",
              [s.degree(f, t) for f in polys], ": simple, disjoint roots PASS")


def cross_matrix(v):
    a, b, c = v
    return s.Matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])


def lie_closure(gens):
    basis, vecs = [], s.zeros(gens[0].rows ** 2, 0)

    def add(m):
        nonlocal vecs
        v = m.reshape(m.rows ** 2, 1)
        if vecs.row_join(v).rank() > len(basis):
            basis.append(m)
            vecs = vecs.row_join(v)

    for g in gens:
        add(g)
    i = 0
    while i < len(basis):
        for j in range(i):
            add(basis[i]*basis[j] - basis[j]*basis[i])
        i += 1
    return len(basis)


def full_space_geometry():
    p1 = s.Matrix(s.symbols("a0:3"))
    p2 = s.Matrix(s.symbols("b0:3"))
    z = s.zeros(3, 1)
    shears = (2*p1).col_join(z).row_join(z.col_join(2*p2)).row_join(p2.col_join(p1))
    angular = (-cross_matrix(p1)).row_join(-cross_matrix(p2))
    assert zero_matrix(angular * shears)
    sub = dict(zip(list(p1)+list(p2), [1, 0, 0, 0, 1, 0]))
    assert shears.subs(sub).rank() == angular.subs(sub).rank() == 3
    print("Shears have generic rank 3 and are exactly ker(q -> L) PASS")
    eye, zz = s.eye(3), s.zeros(3)
    gs = []
    for e in eye.columnspace():
        j = cross_matrix(e)
        gs += [j.row_join(zz).col_join(zz.row_join(zz)),
               j.row_join(-j).col_join((-j).row_join(j)) / 2]
    dim = lie_closure(gs)
    assert dim == 15
    print("so(3) on p1 and on p1-p2 generate dimension", dim, "PASS")
    # On the plane p1^perp, ell1=(0,L_y,gamma) for p1=e_x,p2=e_y.
    ly = s.Symbol("L_y", nonzero=True)
    ell_plus, ell_minus = s.Matrix([0, ly, s.I*ly]), s.Matrix([0, ly, -s.I*ly])
    assert ell_plus.dot(ell_plus) == ell_minus.dot(ell_minus) == 0
    assert s.Matrix.hstack(ell_plus, ell_minus).rank() == 2
    print("A generic fixed-(p,L) fibre reaches both independent null directions PASS")


def constrained_residues():
    t, A, B, u, v, z = s.symbols("t A B u v z")
    q1, q2 = s.Matrix([A, 0]), s.Matrix([B, 0])
    p1, p2 = s.Matrix([u, B*z]), s.Matrix([v, -A*z])
    wedge = lambda a, b: s.det(s.Matrix.hstack(a, b))
    assert s.expand(wedge(q1, p1) + wedge(q2, p2)) == 0
    x, y = q1+t*p1, q2+t*p2
    N = s.expand(wedge(x, y))
    M = s.expand(x*x.T + y*y.T)
    n1, n2 = s.diff(N, t).subs(t, 0), s.diff(N, t, 2)
    residue = (s.diff(M, t).subs(t, 0)*n1 - M.subs(t, 0)*n2) / n1**3
    assert zero_matrix(residue)
    print("GENERAL L=0 orbit through a nonisotropic collinearity:")
    print("  N(t) =", s.factor(N))
    print("  Res_(t=0) [M(t)/N(t)^2 dt] = ZERO MATRIX (not a spanning family)")
    example = {A: 1, B: 2, u: 1, v: 3, z: 1}
    nm, nn = M.subs(example), N.subs(example)
    for root in s.solve(nn, t):
        rm = nm.applyfunc(lambda e: s.residue(e/nn**2, t, root))
        assert zero_matrix(rm)
        print("  explicit orbit root", root, "residue", rm.tolist())
    # At E=0: u=1,v=0,z=I/sqrt(5), so p1^2+p2^2=0, pi != 0.
    ex0 = {A: 1, B: 2, u: 1, v: 0, z: s.I/s.sqrt(5)}
    assert s.simplify((p1.dot(p1)+p2.dot(p2)).subs(ex0)) == 0
    assert s.simplify(wedge(p1, p2).subs(ex0)) != 0
    for root in s.solve(N.subs(ex0), t):
        assert zero_matrix(M.subs(ex0).applyfunc(
            lambda e: s.residue(e/N.subs(ex0)**2, t, root)))
    print("  E=0 example, pi != 0: both residues zero PASS")


def conditional_representation_equation():
    # Once (3.1) has been established, its Peter-Weyl block is the commutant
    # of J3 and J_+^2 (and J_-^2). Use a rational, nonorthonormal weight basis.
    for j in range(9):
        weights = list(range(-j, j+1))
        jp = s.zeros(2*j+1)
        for k, m in enumerate(weights[:-1]):
            jp[k+1, k] = j-m
        coeffs = s.symbols("c0:"+str(2*j+1))
        cm = s.diag(*coeffs)
        equations = list(jp**2*cm - cm*jp**2)
        mat, _ = s.linear_eq_to_matrix(equations, coeffs)
        dim = len(coeffs) - mat.rank()
        assert dim == (1 if j == 0 else 2)
        assert zero_matrix(jp**2 * s.diag(*[(-1)**m for m in weights])
                           - s.diag(*[(-1)**m for m in weights]) * jp**2)
        print("Conditional (3.1) weight block j =", j, "dimension", dim, "PASS")


def primitive_and_control():
    q = s.Matrix(s.symbols("q0:3"))
    p = s.Matrix(s.symbols("p0:3"))
    u = s.Matrix(s.symbols("u0:3"))
    Q, ell = q.dot(q), q.cross(p)
    num = q.cross(u).dot(ell)
    # Differentiate N/(ell^2 sqrt(Q)), then clear sqrt(Q).
    dn = sum(p[i]*s.diff(num, q[i]) for i in range(3))
    assert s.expand(dn*Q-num*q.dot(p)+q.dot(u)*ell.dot(ell)) == 0
    k = s.Matrix([0, 0, 1])
    u_rl = ell.cross(k)  # derivative of (p cross ell)_z at fixed ell
    assert s.expand(q.cross(u_rl).dot(ell)-q[2]*ell.dot(ell)) == 0
    print("Full-space Coulomb primitive and Runge-Lenz cancellation PASS")


if __name__ == "__main__":
    radical_orbits()
    full_space_geometry()
    constrained_residues()
    conditional_representation_equation()
    primitive_and_control()
    print("ALL SPECIFIED CHECKS PASSED; the sector residue claim is disproved.")
