# Independent analytic-coefficient port, TASK 1

Codex, 2026-12-06. This was written before opening
`../README.md` or any of Claude's scripts in `symmetry_full_analytic/`.
Read: `../COLLAB.md`, `../../symmetry_logs/README.md`,
`../../symmetry_full/README.md`, its `codex/REVIEW_3.md`, and the existing
six-dimensional CKT certificate source. No changes to `symmetry_full/`.
No commits. The requested Decision-log append is the sole write outside
this `codex/` directory.

## Verdict and dependencies

1. **Finite type in every dimension d >= 3 and every rank n is proved.**
   An elementary commutative-algebra proof gives an explicit, large bound.
   Using the established classification of flat conformal Killing tensors
   gives the optimal bound **N_n = 2n+1**, including the requested
   constant-coefficient identities for an inhomogeneous equation. This is
   an all-rank proof, not extrapolation of the n <= 3 certificate.
2. **The full-space additive-extension lemma is proved below**, conditional
   on the algebraic Steps B1/B2 and angular polynomial conclusion already
   accepted in `symmetry_full`. It permits finitely many primitives times
   arbitrary angular enveloping-algebra elements. The proof replaces
   parity by a closed-form residue argument, supplies a separate argument
   at E=0, and controls the possible nonalgebraic free integration constants
   in B2. Together with algebraic de Rham comparison this proves
   **Theorem 1'**, conditional on the same accepted algebraic theorem and
   the cited general mathematical inputs.
3. **Sector finite type survives as a finite-jet assertion.** The literal
   assertion that sufficiently high derivatives are constant-coefficient
   expressions in the forcing alone does not survive a connection term.
   Even the actual S/P-even top equation has a nonconstant rank-zero
   solution. General first-order coupled systems can have infinite
   non-unipotent monodromy or single-valued transcendental intertwiners.
   These are counterexamples to the unrestricted route, not to the actual
   Coulomb sector theorem. A precise additional lemma needed for those
   sectors is stated below. **Theorem 2' is not proved here.**
4. **Theorem A' follows from Theorem 1'** for finite polynomial expressions
   in local analytic primitives. No new differential-algebra theorem is
   needed for that corollary.

This is a written mathematical proof, not a formal proof-assistant
verification. The small exact checks at the end verify specific formulas;
they do not certify the all-rank statements or the entire residue proof.

## 1. Finite type: all ranks, with an explicit fallback proof

Write Q(xi)=sum xi_i^2 and

    W_n = C[xi]_n / Q C[xi]_(n-2),
    h_n(d) = dim W_n = binom(n+d-1,d-1)-binom(n+d-3,d-1).

The second binomial is zero for n<2. Choose any constant linear
representative space, for example xi_1-degree <=1. Let

    C_n = [xi . partial_x] : functions with values in W_n -> W_(n+1).

### 1.1 Elementary explicit existence, without a CKT classification

Let M_n(k):W_n -> W_(n+1) be multiplication by xi.k modulo Q. Its
entries are linear in k. For k != 0 it is injective: C[xi]/(Q) is an
integral domain when d>=3, and xi.k is a nonzero element of that domain.
Consequently the ideal J of maximal minors of M_n is homogeneous,
generated in degree h=h_n(d), and has zero locus {0} in C^d_k.

Choose d generic constant linear combinations f_1,...,f_d of those
minors with common zero locus {0}. Such a choice exists by successive
prime avoidance (equivalently, successive generic hyperplane sections of
the basepoint-free linear system on projective space). They are a
homogeneous system of parameters in C[k], hence a regular sequence.
The quotient has Hilbert series

    (1+t+...+t^(h-1))^d.

Thus every monomial of degree

    N_el(n,d) = d(h_n(d)-1)+1

belongs to (f_1,...,f_d), hence to J. For each maximal minor Delta,
the adjugate of its selected square submatrix supplies a polynomial
matrix L_Delta with

    L_Delta(k) M_n(k) = Delta(k) Id_(W_n).

Combining these identities gives, for every |a|=N_el, a polynomial
matrix L_a(k) such that

    k^a Id = L_a(k) M_n(k).

Substitution k=partial_x proves

    partial^a sigma = L_a(partial_x) F,   whenever C_n sigma=F.

The L_a can be chosen homogeneous of degree N_el-1. This is the
requested kind of constant-coefficient expression. It works equally for
analytic germs and formal power series, and is an explicit all-rank
bound. It is very far from sharp; for d=6 it begins 1,31,115,... .

### 1.2 Sharp bound using the flat CKT classification

**Established input.** All local flat rank-n trace-free conformal Killing
tensors in dimension d>=3 come from constant ambient tensors of Young
type (n,n). The ambient formula in Eastwood, Proposition 1, uses n factors
of the skew expression X_[A Z^i_(B)], where

    X=(1,x,-x.x/2),       Z^i=partial_i X.

Each such skew expression has x-degree at most two. Therefore every
local solution of C_n sigma=0 has polynomial coefficients of degree
<=2n. Trace-free and reduced representatives are related by constant
linear maps. The same conclusion holds after complexification. This is
the substantive classification input, including local completeness; it
is not inferred from dimension counting.
Reference: [Eastwood, Higher symmetries of the Laplacian, §3,
Proposition 1](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p13.pdf).

Here is the extra linear-algebra argument needed for the inhomogeneous
identity. Put N=2n+1 and consider the constant prolongation map

    A_N : Sym^N(C^d)^* tensor W_n
            -> Sym^(N-1)(C^d)^* tensor W_(n+1).

Its kernel consists exactly of homogeneous polynomial solutions of
x-degree N. The classification makes this kernel zero. Choose a
constant left inverse B_N. Differentiate C_n sigma=F a total of N-1
times; the result is

    A_N(partial^N sigma) = partial^(N-1) F.

Apply B_N. This proves **all** requested identities at N=2n+1.
No compatibility assumption on F beyond existence of sigma is needed.
The argument also proves the formal statement, since it acts on finite
jets, even though the classification input was stated for analytic
solutions.

This order is optimal uniformly: the nth power of a nonzero special
conformal vector symbol is a nonzero class modulo Q with x-degree 2n.
Thus an identity involving only F cannot annihilate all derivatives of
order <=2n. For n=0 the assertion is simply partial_i sigma=F_i.

**Certification distinction.** The existing `ckt_degree_bound_r6.py`
certifies absence of homogeneous degree-(2n+1) solutions by exact ranks
only for n<=3 in the recorded study. This independently certifies the
needed injectivity of A_N in those ranks. Above rank three the sharp
statement here uses the cited all-rank classification, not a new rank
computation. The large bound in §1.1 does not use that classification.

## 2. Full-space continuation and the nonzero fixed space

Put q=(q1,q2), and use the following algebraic polynomials:

    Q1=q1.q1, Q2=q2.q2, Q12=(q1-q2).(q1-q2),
    R=Q1+Q2, C=q1.q2, G=Q1 Q2-C^2.
    Sigma={Q1 Q2 Q12 R G=0} subset C^6, U=C^6 minus Sigma.

Take U' to be the connected finite etale radical cover of U containing
the selected germ, adjoining

    r1^2=Q1, r2^2=Q2, r12^2=Q12, rho^2=R, w3^2=4G.

It is smooth affine, with function field F_6 and regular algebraic ring
O=Gamma(U',O_alg). Equivalently localize the radical coordinate ring by
Q1 Q2 Q12 R G. All Cartesian partial derivatives lift to derivations of
O. The potential and all its derivatives belong to O. Fix a base point
in U' and write Gamma'=pi_1(U'). Its universal cover is used for all
continued coefficients and primitives.

### 2.1 Structure lemma

Let V_n be reduced analytic symmetries of order <=n at the base point.
Right division is by H using its constant nonzero partial_1^2 coefficient.
The determining equations are triangular in differential order:

    C_k sigma_k = F_k(sigma_(k+1),...,sigma_n),  F_n=0,

where each F_k is a linear differential expression over O. There is also
the final order-zero equation; continue that equation as well.

Finite type gives finite-dimensionality and the crude bound

    dim V_n <= sum_(k=0)^n h_k(6) binom(2k+6,6).

Descending integration of the finite-type identities continues each
coefficient along every path in U'. Compatibility identities hold by
analytic continuation. This produces no new singular locus: the only
matrix inversions in those identities are constant ones. One can
equivalently retain finitely many jets and obtain a triangular algebraic
first-order transport system.

The top symbol is a single-valued polynomial. Hence monodromy differences
lower differential order:

    (gamma-1)V_k subset V_(k-1), V_(-1)=0.

In particular I^(n+1)V_n=0 for the augmentation ideal I of C[Gamma'].
This is a simultaneous nilpotence assertion, stronger than saying that
each monodromy matrix individually has eigenvalues one.

If an element is fixed, all its coefficients belong to O. Indeed descend
in differential order. Once higher coefficients are regular algebraic,
all derivatives of order 2k+1 of a coefficient a are regular algebraic.
For every derivative b of order 2k, db is a regular algebraic one-form.
Since b is single-valued, this form has zero periods. Algebraic de Rham
comparison in degree one makes it d b_alg with b_alg in O. Thus b is
regular algebraic up to a constant. Descend derivative order, then
differential order.

The comparison input used here is: on a smooth affine complex variety,
the cohomology of the complex of global regular algebraic forms is its
complex singular cohomology. In particular zero periods imply an
algebraic primitive, and every degree-one cohomology class has a regular
closed algebraic representative.
Reference: [Grothendieck, On the de Rham cohomology of algebraic varieties
(1966)](https://numdam.org/articles/10.1007/BF02684807/).
Single-valuedness alone would not imply algebraicity.

By the accepted algebraic Theorem 1,

    V_n^(Gamma') = T_n := red(U(so(3))_(<=n)).

The PBW monomials of angular order <=n give a basis of this space;
dim T_n=binom(n+3,3). They are fixed under monodromy. Their independence
after reduction follows by fixing a generic q: p -> L(q,p) is onto and
the kinetic quadratic form is not a polynomial in L alone.

### 2.2 A quotient-fixed vector really does give several primitives

Suppose gamma S-S is in T_n for every gamma. Choose a constant basis
t_1,...,t_b of T_n, represented by reduced angular operators over O.
Write

    gamma S-S = sum_j a_j(gamma)t_j.

Each a_j is an additive homomorphism Gamma' -> C because all t_j are
fixed. By **surjectivity** of degree-one algebraic de Rham comparison,
choose regular closed forms omega_j on U' with these periods. Integrate
on the universal cover to obtain c_j with dc_j=omega_j. Then

    S_0 = S-sum_j c_j t_j

has single-valued coefficients.

Do not apply the fixed-symmetry assertion to S_0: it need not itself be
a symmetry. Instead its reduced determining equations have regular
algebraic forcing. The determining operator applied to c_j t_j depends
only on derivatives of c_j, because its c_j-multiple is zero for the
symmetry t_j. Thus that forcing is over O. The same downward finite-type
and zero-period argument, now inhomogeneous, proves S_0 is over O.
This uses **injectivity** of the same comparison map. Consequently

    S = S' + sum_j c_j red(t_j), S' over O, dc_j in O dq.       (2.1)

Both uses of comparison are necessary in this proof. Merely naming the
coefficient cocycles does not construct the algebraic one-forms.

## 3. What replaces E1: the angular additive-extension lemma

**Lemma E_T.** Let Z1 lambda !=0, with Z2,E arbitrary. Suppose

    S = S' + sum_(j=1)^b c_j t_j,

where S' is over F_6, t_j belong to U(so(3)), the sum is finite, and
dc_j is an algebraic closed one-form over F_6. If HS=RH locally, then

    S = AH+P(Lhat).

Equivalently its reduced representative belongs to T. There is no claim
that every named c_j is algebraic: dependent t_j can make primitives
cancel, or t_j can be zero. The operator statement is what is required.

The proof uses the algebraic B1/B2 lemmas of `symmetry_full`, but does
not assume that their algebraic conclusion applies to a logarithmic
symbol. The following two repairs supply that missing justification.

### 3.1 Free-transport polynomiality

**Lemma F.** If a(q,p) is a finite polynomial in p with analytic q
coefficients and

    D a = 0 mod (T-E), D=p.partial_q, T=p.p/2,

then the reduced representative of a has polynomial q coefficients.
This holds also at E=0.

*Proof.* Divide by p_1^2+...+p_6^2-2E and order the remainder by p-degree.
Its highest coefficient satisfies the homogeneous flat CKT equation.
Every lower coefficient satisfies that equation with forcing consisting
of constant multiples of derivatives of higher coefficients. Inductively
the forcing is polynomial in q. Finite type says sufficiently high
derivatives of the coefficient are polynomial, so the analytic coefficient
itself is polynomial. This last implication follows by its Taylor series
at one point. Descend to degree zero. At E=0 the equations even separate
by p-degree. No division by E occurs. QED.

An important consequence is that a free integration constant cannot be
an arbitrary transcendental function if it remains polynomial in p.

### 3.2 Homogeneous primitives and the infinity residue repair

Expand a closed algebraic one-form omega=dc under simultaneous scaling
q -> t q. Each weight-k component omega_k is closed. With the Euler
field X=q.partial_q, Cartan's formula gives, for k!=0,

    omega_k = d( i_X omega_k / k ).

All those homogeneous primitives are in F_6. The only exceptional
component is omega_0. Choose its local primitive c_0. Then

    X c_0 = kappa in C.

Locally c_0=kappa log ell(q)+h(shape), with ell any nonzero homogeneous
linear radial coordinate. Its character components can be defined by
projecting dc_0 and then integrating; additive constants can be put into
the algebraic part. For every nontrivial radical character chi,

    i_X (dc_0)_chi = 0.                                  (3.1)

This does **not** say that those character components vanish. For
example log((q1x+r1)/sqrt(q1y^2+q1z^2)) has a degree-zero component odd
under r1. Thus the distance-field parity proof is unavailable here.

For E!=0, on a generic free line q=q0+t p the direction p avoids all
polar divisors of a given homogeneous component. In a radial chart,
(3.1) makes c_(0,chi)(q0+t p) analytic in 1/t near infinity.
Its derivative has zero residue there. The only possible radial log
residue kappa is in the trivial character. Multiplication by any
P(L) preserves this statement, because L is constant along a free line.

**Additional argument required at E=0.** Now R(p)=p.p=0, so the
direction always lies on the divisor R=0. One cannot use the preceding
generic-direction sentence. At a smooth generic point of any divisor,
the residue of a closed meromorphic algebraic one-form is a constant
on that divisor: in a local uniformizer z, closedness forces the
coefficient of dz/z to be locally constant in the tangential variables.
Higher polar terms are locally exact and do not contribute to a
one-variable residue. This also applies on the normalization of a finite
algebraic cover, where one uses its uniformizer.

On R=0 one has Q2=-Q1. The boundary of the radical cover therefore has
two generic primes distinguished by r2=+i r1 or r2=-i r1; rho is the
ramified uniformizer. The decomposition group at either prime contains

    (r1,r2) -> (-r1,-r2),
    r12 -> -r12,

with the other radical signs fixed. To check that no hidden additional
splitting invalidates this assertion, Q1,Q12,G have independent square
classes in C(R=0). Their simple prime divisors can be chosen respectively
as Q1=Q2=0, C=0 on R=0, and
(q1+i q2)^2=0 on R=0. The first two are products of irreducible
three-variable null cones after an invertible linear change; for the
third, write u=q1+i q2, v=q1-i q2, so R=u.v and its generic locus is
u^2=u.v=0. It is irreducible, with simple vanishing and Q1,C nonzero
generically. Thus the three square classes have independent valuations.

A constant residue is fixed by each of these decomposition-group
elements. A form in the character odd in r1 alone changes sign under
the first; a form odd in r12 alone changes sign under the second.
Their residues must be zero. The radial term in (3.1) is already zero.
Pullback along a generic free line consequently has zero residue at
each point over t=infinity in precisely the two isolated Coulomb
characters needed for B1. Generic zero-energy p avoids the other
homogeneous polar divisors; any divisor forced by p.p=0 is this R
divisor. Ramification changes the multiplicity of a residue, not its
vanishing.

This is a closed-form/decomposition-group argument, not a parity-of-
homogeneous-degrees argument. It treats E=0 directly.

### 3.3 Proof of E_T

Use PBW angular monomials t_alpha, grouping the primitive coefficients
accordingly. Work with the reduced operator. Right reduction of c t is
c red(t), since the coefficient c is on the left. Reduction preserves
the upper bound on coefficient homogeneity. If t_alpha has angular
order m=|alpha|, the degree-m coefficient part of its reduced symbol
restricts on the free shell to

    P_alpha(L)=L_1^alpha_1 L_2^alpha_2 L_3^alpha_3.

All lower coefficient-degree parts are algebraic. Quantum corrections
lower that degree, and replacing a trace by V-E does not increase it.

Expand each primitive as in §3.2. Nonzero weight pieces have algebraic
homogeneous coefficients. Thus every coefficient-degree component of S
is algebraic except for finitely many exceptional c_(alpha,0) times
angular symbols. The expansion is bounded above in integral degree and
may include one power of a radial logarithm in the exceptional pieces.
It is legitimate to compare these generalized homogeneous degrees:
differentiation lowers degree by one and can differentiate the logarithm;
V has degree -1. Such a comparison does not assume that c is rational.

Let m be the largest angular order with an exceptional primitive not yet
known to be algebraic, and d the largest nonzero coefficient degree.
If there are no such primitives, put m=-infinity. At degrees above m
all components are algebraic.

If d<m, the vanishing degree-m component already implies that all
c_(alpha,0) of angular order m are algebraic. If d=m, the top transport
equation is

    D s^0 = 0 mod (T-E).

Lemma F says s^0 is polynomial in q. Thus here too those exceptional
primitives are algebraic. For this inference the P_alpha(L) of fixed
order m are linearly independent over F_6 on the shell: at generic
fixed q the angular map is onto and its three-dimensional kernel has
a nondegenerate kinetic restriction, so every generic L has shell
momenta. Coefficient extraction therefore recovers each c_(alpha,0)
algebraically. Decrease m and repeat as necessary. An algebraic c_0
with Xc_0=kappa actually has kappa=0 (a rational function on a scaling
line cannot have derivative kappa/t unless kappa=0), so it can be
treated as an ordinary homogeneous algebraic component thereafter.
Also a polynomial generalized homogeneous component has no logarithmic
Jordan part: Euler is diagonalizable on polynomials. Thus its ordinary
homogeneity degree is d, as required when applying the graded B steps.

We may consequently assume d>m. The leading s^0 and its free multiplier
are algebraic (in fact Lemma F gives polynomial q coefficients). The
algebraic Step A conclusions hold. If d>=m+2, the next s^1 is algebraic
as well, and the accepted algebraic B1/B2 proof applies without change.
The only new case is d=m+1. Its possibly nonalgebraic next symbol is

    s^1 = a(q,p)+sum_(|alpha|=m) c_(alpha,0)(q) P_alpha(L),

on the shell, with a algebraic and polynomial in p after reduction.

In either isolated Coulomb character, the B1 transport identity is the
same algebraic differential identity as before. Its left side is now a
derivative of an algebraic expression plus the displayed exceptional
primitives times constants of the free flow. By §3.2 those derivatives
have zero residues at the generic infinities used by B1, at every E.
Therefore B1 still forces Ya=Yb=Yc=0 and yields

    s^0 = f(p,L) mod (T-E), f rational in (p,L).

Here a,b,c in Ya,Yb,Yc denote the momentum Gram entries of the accepted
B1 proof, not the primitive coefficients. No assertion that the
derivative of a general multivalued primitive has zero residue is being
made.

It remains to justify B2, whose original algebraicity hypothesis cannot
just be ignored. Put s^0=f+k(T-E). For the nuclear character the known
rational particular solution is

    h = -Z1 (q1 cross u).ell1 / (ell1.ell1 r1),
    u=partial_(p1) f at fixed L, ell1=q1 cross p1,
    D(s^1_1-k V1-h)=0 mod (T-E).

Choose a nonzero polynomial B(p,L), with a sufficiently high power, to
clear the momentum denominators of f,u,k. Both B and ell1.ell1 are
free-flow constants. Hence

    F = B(p,L)(ell1.ell1)(s^1_1-k V1-h)

is polynomial in p with analytic q coefficients and DF=0 on the shell.
Lemma F makes its reduced coefficients polynomial in q. It follows that
s^1_1 has algebraic q coefficients: its rational reconstruction from F
has algebraic coefficients, and it was already a finite reduced
polynomial in p. For example, evaluation at finitely many generic
constant shell momenta extracts all those coefficients by an invertible
constant interpolation matrix. This argument uses generic nonzero
momenta also when E=0. The pair character has the same proof, replacing
ell1 by (q1-q2) cross (p1-p2).

We have recovered exactly the algebraicity and absence of momentum
poles required by B2. Its accepted null-cone argument now gives

    s^0=P(L), homogeneous of degree d>=0.

Subtract P(Lhat) with the same ordered top symbol and reduce again.
This lowers d and introduces no new primitives. Whenever d reaches an
exceptional angular order m, the preceding free-transport argument
removes that exceptional component first. There are finitely many
exceptional orders and only finitely many nonnegative integral degrees.
A nonzero residual operator of negative top degree is impossible by
the same leading-symbol conclusion. Thus every graded component of
the remainder vanishes.

Finally this formal comparison implies an actual local identity. On a
generic radial chart the algebraic one-forms have convergent Laurent
expansions at infinity; their primitives have convergent Laurent-log
expansions with analytic shape germs. Finite sums of their products
with algebraic coefficients therefore have injective such expansions.
Alternatively differentiate the vanishing expansions and use
injectivity for algebraic functions, retaining the finitely many
integration constants. A zero expansion here is not being identified
with an arbitrary divergent formal series. Continue the resulting
identity back to the original germ. This proves E_T. QED.

**Scope of this proof.** It reuses the accepted rational descent,
null-cone regularity, Lie-generation and polynomial-section lemmas of
the algebraic Theorem 1. The new parts are Lemma F, the residue repair
(including the boundary calculation at E=0), denominator clearing of
the free integration constant, and the finite exceptional-order
descent. A proof omitting any of the middle two parts would leave a
real gap.

## 4. Theorem 1' and Theorem A'

If V_n/T_n were nonzero, simultaneous unipotence would give a nonzero
fixed vector in that quotient. A representative S would satisfy
gamma S-S in T_n. Section 2.2 gives (2.1); E_T puts it back in T_n,
a contradiction. Therefore V_n=T_n for every n.

For an original point x0 on one of the auxiliary divisors in Sigma,
but where H is analytic, choose a nearby generic point in U. The
conclusion there is S=AH+P(Lhat). Right divide S-P(Lhat) by H near x0,
using the constant Cartesian leading coefficient. Its analytic
remainder vanishes on a nonempty open set and hence identically. Thus
the same conclusion holds at x0 with analytic A. This proves Theorem
1' at every point allowed in the question, with no restriction on E.

If the coefficients lie in F_6[c_1,...,c_b], dc_j in F_6 dq, choose a
regular local branch away from their poles and integrate the closed
forms there. The resulting coefficients are analytic germs, so
Theorem 1' immediately gives

    S=AH+P(Lhat).

Moreover division by H stays within this differential coefficient ring,
so A can be chosen in that ring when the original coefficients are.
This is Theorem A'. It does not require algebraic independence of the
primitives, shift automorphisms, or an Ostrowski-Kolchin input.

## 5. Sectors: what finite type does and does not prove

Apply the usual algebraic change, conformal multiplier and scalar gauge
that put the scalar S operator into flat three-variable form. A pair
of sector operators then has common scalar principal part

    H_A=Delta 1 + b_A^i partial_i + v_A,
    H_B=Delta 1 + b_B^i partial_i + v_B,

with algebraic matrix coefficients on an explicitly enlarged regular
open subset of the distance/flat-coordinate cover. For the top
reduced symbol sigma of an intertwiner, the equation, up to the chosen
normalization, is

    [xi.partial sigma + (b_B(xi)sigma-sigma b_A(xi))/2] mod Q = F.
                                                               (5.1)

This is a conformal Killing equation with a connection on
Hom(E_A,E_B). Its differential principal symbol is a direct sum of
copies of the scalar CKT symbol. The first-order couplings change the
zeroth-order part of (5.1), not that principal symbol.

### 5.1 Finite jets, yes; constant-coefficient annihilation, no

Differentiate (5.1) N-1 times, N=2n+1. The coefficient matrix on the
Nth derivatives of sigma is exactly A_N tensor Id. A constant left
inverse therefore expresses those derivatives in terms of

    derivatives of sigma of order <=N-1,
    derivatives of F of order <=N-1,
    algebraic coefficients and derivatives of the connection.

This proves finite type for every rank and every matrix size. Applied
downward in differential order it bounds the analytic intertwiner
space by

    rank(E_A) rank(E_B) sum_(k=0)^n (2k+1) binom(2k+3,3)

in flat dimension three. It also gives a finite algebraic transport
system for the relevant jets, avoiding its poles. Extra determining
constraints must be retained; arbitrary solutions of an ambient jet
system need not be intertwiners.

The stronger scalar FT formula with **only F** on the right is false
after adding a connection: partial_z sigma=(alpha/z)sigma has
sigma=z^alpha even when F=0. Nor may the lower-jet terms just be
discarded in a continuation/unipotence argument.

There is already a concrete illustration in the actual sector data.
With x=r1^2,y=r2^2,z=q1.q2 and K=xy-z^2,

    H_(P-even)=H_S-2 partial_x-2 partial_y.

The rank-zero top equation for S -> P-even has the nonconstant solution

    sigma=K^(-1/2)=2/w3.

Indeed all first-derivative terms in
H_(P-even)(sigma f)-sigma H_S f cancel. The remaining multiplication
term is

    (x+y)/(2 K^(3/2)) f,

so sigma is **not** a full intertwiner. This distinguishes a top-symbol
solution from a solution of the entire determining system. In the flat
coordinates sigma is proportional to 1/w3, still nonconstant; the
literal scalar rank-zero FT conclusion would incorrectly make it
constant. This example is algebraic and creates no counterexample to
Theorem 2'.

### 5.2 General coupled systems refute the automatic monodromy route

On {z!=0} subset C^3 let H_A=Delta-U with arbitrary algebraic U, and set

    g=z^alpha,
    H_B=g H_A g^(-1)
       =Delta-2 alpha/z partial_z + alpha(alpha+1)/z^2-U.

Then D=g is an order-zero intertwiner, H_B D=D H_A, although both
operators have algebraic coefficients. For irrational alpha its
monodromy is multiplication by exp(2 pi i alpha). No finite cover
makes this unipotent. At order zero there is no AH_A ambiguity.

For a different obstruction take g=exp(z). Then

    H_B=Delta-2 partial_z+1-U, D=exp(z).

Monodromy is trivial and D is single-valued everywhere, but it is not
algebraic. This shows that even unipotence plus single-valuedness is
insufficient for general algebraic connection systems. Degree-one de
Rham comparison does not repair it, because dD is not an algebraic
one-form. Both examples can be put on the diagonal of larger matrix
systems and allow any energy inside U.

### 5.3 Exact missing lemma for the specified Coulomb sectors

The counterexamples above are not claimed to arise from polynomial
SO(3) covariants. Their first-order terms are chosen gauges; the actual
sector connection has more structure. The following is a sufficient
sector-specific lemma, and is **not established here**:

> For each pair of fixed integer-spin/parity multiplicity systems and
> each rank k, on a specified finite algebraic cover with function field
> contained in the allowed coefficient field, the prolonged homogeneous
> equation (5.1), on its compatible jet subbundle, has an algebraic
> fundamental frame. Equivalently this compatible flat connection is
> algebraically trivial on that cover. Its compatible inhomogeneous
> equations admit variation of constants in this algebraic frame, with
> algebraic forcing and no additional transcendental diagonal factor.

One must specify the open set and exclude poles of this frame and its
inverse. A cover may depend on the finite order bound n; take a common
finite cover for k<=n and the selected pair. An algebraic frame is
stronger than finite monodromy: it also excludes the exp(z) example.
Conversely finite monodromy together with algebraicity of all its
homogeneous local sections would supply such frames after restricting
to a regular open set and to the compatible subbundle.

With this lemma, downward variation of constants would make the full
intertwiner system triangular with trivial algebraic diagonal blocks.
Its monodromy would be simultaneously unipotent; fixed elements would
be algebraic by successive zero-period/de Rham arguments. This is the
sector replacement for the polynomial top symbols used in §2.1.
Finite type alone supplies none of these diagonal-block conclusions.

There would still be an additive-extension step. For A!=B the
algebraic intertwiner theorem makes the fixed space zero, so a nonzero
unipotent space is immediately impossible. For A=B the fixed space is
C Id; a quotient-fixed vector gives D=D_alg+c Id, with dc algebraic,
provided the variation-of-constants/descent lemma is available. One
must additionally prove that such an additive extension is trivial for
the actual sector operator. E_T concerns full-space symmetries and
does not automatically apply to an operator defined only on a sector.
A finite-order lifting preserving the analytic/algebraic coefficient
classes and taking this identity to a full-space symmetry would suffice;
it is not supplied here. The scalar S case is precisely the accepted
E1 of `symmetry_logs`.

Thus the outstanding ingredients for Theorem 2' by this route are
**an algebraic frame for the twisted top systems and the same-sector
additive-extension lemma (or an appropriate lifting theorem)**.
The algebraic fixed-sector theorem and the scalar finite-type lemma,
even together, do not establish them.

## 6. Checks, limitations, and reproducibility

Ran, with bytecode writes disabled:

    ~/.venvs/sao/bin/python derivations/symmetry_full_analytic/codex/check_independent_1.py

Output: `out_independent_1.txt`. It checks exactly:

* the d=6 rank-one prolongation ranks in x-degrees two and three,
  including the sharp-bound injectivity at degree three;
* both arbitrary-potential conjugation identities;
* the actual S/P-even top-symbol solution and its nonzero remainder;
* Euler contraction and a generic-line zero residue of a nontrivial
  odd-radical degree-zero primitive;
* an explicit angular-symbol section on the free shell, valid also
  at E=0.

The script initially encountered a SymPy simplification failure for
symbolic powers z^alpha; expanding the exact differential identity
before simplification resolves it. The resulting residual is identically
zero, without assumptions forcing alpha to be integral.

No large CKT certificate was rerun or extended beyond the independent
small rank-one check just listed. In particular the script
does not certify the new generic-boundary decomposition-group argument;
that argument is the written square-class/divisor proof in §3.2. No
claim of Theorem 2' is made. Theorem 1' and A' depend on the accepted
algebraic full-space B1/B2 proof, algebraic de Rham comparison, and (for
the sharp rather than the fallback FT bound) the flat CKT classification.
