"""Small exact checks for INDEPENDENT_1; no claim of an all-rank certificate."""
import sympy as s
from flint import fmpz_mat

def compositions(total, size):
    if size == 1:
        yield (total,)
    else:
        for head in range(total+1):
            for tail in compositions(total-head, size-1):
                yield (head,)+tail

# Independent small prolongation check for rank-one symbols in d=6.
# There are six unknown symbol coefficients; reduction of xi_0^2 is
# the only trace reduction needed in this rank.
for degree, expected_nullity in [(2, 6), (3, 0)]:
    xm = list(compositions(degree, 6))
    ym = list(compositions(degree-1, 6))
    wm = [a for a in compositions(2,6) if a[0] <= 1]
    rows = {(a,b): i for i,(a,b) in enumerate((a,b) for a in wm for b in ym)}
    matrix = fmpz_mat(len(rows), 6*len(xm))
    for xi in range(6):
        for j, power in enumerate(xm):
            for deriv in range(6):
                if power[deriv] == 0:
                    continue
                xp = tuple(power[a]-(a == deriv) for a in range(6))
                ep = tuple(int(a == xi)+int(a == deriv) for a in range(6))
                if ep[0] == 2:
                    terms = [(tuple(2*int(a == b) for a in range(6)), -1) for b in range(1,6)]
                else:
                    terms = [(ep, 1)]
                for trace_power, sign in terms:
                    row = rows[(trace_power, xp)]
                    col = xi*len(xm)+j
                    matrix[row,col] += sign*power[deriv]
    rank = matrix.rank()
    assert matrix.ncols()-rank == expected_nullity
    print(f'PASS d=6 rank-one prolongation, x-degree {degree}: '
          f'{matrix.nrows()} x {matrix.ncols()}, rank {rank}, nullity {expected_nullity}')

x, y, z, alpha = s.symbols('x y z alpha')
f = s.Function('f')(x, y, z)
u = s.Function('u')(x, y, z)

def lap(a):
    return sum(s.diff(a, v, 2) for v in (x, y, z))

# Rational-coefficient conjugates with arbitrary scalar potential u.
for g, log_d, log_dd, label in [
    (z**alpha, alpha/z, alpha*(alpha-1)/z**2, 'irrational power'),
    (s.exp(z), s.Integer(1), s.Integer(1), 'exponential'),
]:
    # g Delta g^-1 = Delta - 2 (g'/g) d_z + 2(g'/g)^2-g''/g.
    hb_gf = lap(g*f) - 2*log_d*s.diff(g*f, z) + (2*log_d**2-log_dd-u)*g*f
    assert s.simplify(s.expand(hb_gf-g*(lap(f)-u*f))) == 0
    print(f'PASS conjugation/intertwiner: {label}')

# Genuine S -> P-even top-order equation; this is NOT a full intertwiner.
K = x*y-z*z
h = K**s.Rational(-1, 2)
def hs(a):
    return -s.Rational(1, 2)*(4*x*s.diff(a,x,2)+4*y*s.diff(a,y,2)
        +(x+y)*s.diff(a,z,2)+4*z*s.diff(a,x,z)+4*z*s.diff(a,y,z)
        +6*s.diff(a,x)+6*s.diff(a,y))
def hp(a):
    return hs(a)-2*s.diff(a,x)-2*s.diff(a,y)
res = s.simplify(s.expand(hp(h*f)-h*hs(f)))
assert s.simplify(res/f - (x+y)*h/(2*K)) == 0
assert s.simplify(s.diff(res, s.diff(f,x))) == 0
assert s.simplify(s.diff(res, s.diff(f,y))) == 0
assert s.simplify(s.diff(res, s.diff(f,z))) == 0
print('PASS actual S -> P-even top symbol h=(xy-z^2)^(-1/2)')
print('     zeroth remainder = (x+y)/(2(xy-z^2)^(3/2)); not an intertwiner')

# An odd-radical, degree-zero primitive: parity is unavailable but its
# restriction to a generic radial line has zero logarithmic residue.
a,b,c,pa,pb,pc,t = s.symbols('a b c pa pb pc t')
r = s.sqrt(a*a+b*b+c*c)
primitive = s.log((a+r)/s.sqrt(b*b+c*c))
beta = [s.simplify(s.diff(primitive,v)) for v in (a,b,c)]
assert s.simplify(a*beta[0]+b*beta[1]+c*beta[2]) == 0
# A rational generic sample avoids symbolic square-root branch conventions.
dt = sum(beta[i].subs({a:1+2*t,b:2+3*t,c:3+5*t})*v for i,v in enumerate((2,3,5)))
assert s.limit(t*dt,t,s.oo) == 0
print('PASS Euler contraction and generic-infinity residue of odd primitive')

# A generic fixed-q section proves independence of angular monomials on
# the shell. q1=e1, q2=e2 gives L=(p2z,-p1z,p1y-p2x).
L1,L2,L3,v,E=s.symbols('L1 L2 L3 v E')
p1=s.Matrix([(v+(2*E-L1**2-L2**2-L3**2)/v)/2, L3, -L2])
p2=s.Matrix([0,(v-(2*E-L1**2-L2**2-L3**2)/v)/(2*s.I),L1])
q1=s.Matrix([1,0,0]); q2=s.Matrix([0,1,0])
assert q1.cross(p1)+q2.cross(p2) == s.Matrix([L1,L2,L3])
assert s.simplify(p1.dot(p1)+p2.dot(p2)-2*E)==0
print('PASS angular-symbol independence section, including E=0 (v != 0)')
