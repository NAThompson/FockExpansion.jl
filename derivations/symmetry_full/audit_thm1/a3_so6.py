"""Audit of Theorem 1: the two rotation algebras (p1 at fixed p2; v = p1 - p2 at fixed p1 + p2) generate so(6);
infinitesimal transitivity on M_E minus 0 (E != 0 and on the cone E = 0). Exact rational / Gaussian-rational arithmetic."""
import sympy as sp, itertools
from sympy import I, Rational as Q
def J(k):
    m = sp.zeros(3, 3); a, b = [(1, 2), (2, 0), (0, 1)][k]; m[a, b] = -1; m[b, a] = 1; return m
Z3 = sp.zeros(3, 3)
gens = []
for k in range(3):
    gens.append(sp.Matrix(sp.BlockMatrix([[J(k), Z3], [Z3, Z3]])))                       # delta p1 = J p1, delta p2 = 0
    gens.append(sp.Matrix(sp.BlockMatrix([[J(k), -J(k)], [-J(k), J(k)]])) / 2)            # delta v = J v, delta(p1+p2) = 0
def span_dim(ms): return sp.Matrix([list(m) for m in ms]).rank()
basis = list(gens); dim = span_dim(basis); print('generators: 6, span dimension', dim)
while True:
    new = [a * b - b * a for a, b in itertools.combinations(basis, 2)]
    cand = basis + new
    M = sp.Matrix([list(m) for m in cand]); piv = M.T.rref()[1]
    nb = [cand[i] for i in piv]
    print('  closure step: dimension', len(nb))
    if len(nb) == len(basis): break
    basis = nb
print('generated Lie algebra: dimension', len(basis), '; all antisymmetric:', all(m.T == -m for m in basis), '(so(6) has dimension 15)')
for nm, p in [('E != 0, p = (1,2,3,4,5,6)', sp.Matrix([1, 2, 3, 4, 5, 6])),
              ('E = 0 cone, p = (1,2,2, 3i,0,0)', sp.Matrix([1, 2, 2, 3 * I, 0, 0])),
              ('E = 0 cone, p1 isotropic: p = (1,i,0, 0,0,0)', sp.Matrix([1, I, 0, 0, 0, 0]))]:
    print(f'{nm}: p.p = {sp.expand(p.dot(p))}; rank of the generated fields at p = {sp.Matrix.hstack(*[m * p for m in basis]).rank()} (dim M_E = 5)')
# the two so(3) alone (no brackets) do not span the tangent space at a generic point?
p = sp.Matrix([1, 2, 3, 4, 5, 6]); print('rank of the six generators alone at a generic p:', sp.Matrix.hstack(*[m * p for m in gens]).rank())
