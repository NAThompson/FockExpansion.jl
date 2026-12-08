# Independent derivation 1 — full and sector symmetries

Codex independent workstream, 2026-12-06. This was written before opening
`../README.md`, `../NOTES_claude.md`, or any Claude script in this directory.
Inputs read: `../COLLAB.md` and, as background, the L=0 theorem and method in
`../../symmetry_all_orders/README.md`. No claims below depend on Claude's new
full-space proof. No commits were made.

The main results are explicit P and D systems, an exact first-order classification
on R^6 for every coupling pattern, and exact computational low-order bounds for
sector intertwiners with arbitrary analytic coefficients. The last section gives
my independent expectations and a differential realization of fixed-L parity.
There is **no all-order full-space classification proved here**.

## 1. Independently derived sector operators

Write q=q1, r=q2 and use

    a=q.q, b=r.r, c=q.r, n=q cross r,
    u=r1, v=r2, w=r12;  a=u^2, b=v^2, c=(u^2+v^2-w^2)/2.

Work locally with u v w != 0 and ab-c^2 != 0. The scalar Laplacian is

    Delta_S = 4a da^2 + 4b db^2 + (a+b) dc^2
              +4c(da dc + db dc) +6(da+db).

Here da, db, dc denote differential operators, not multiplication. Indeed

    grad_1 f = 2q f_a + r f_c,
    grad_2 f = 2r f_b + q f_c.

Let U=-Z1/u-Z2/v+lambda/w-E and H_S=-Delta_S/2+U. Every matrix below has
this same potential times the identity.

### Odd P

For psi=q f+r g, the coefficient column (f,g)^T has reduced Laplacian

    Delta_Po = [ Delta_S+4da      2dc          ]
               [ 2dc            Delta_S+4db  ],

so H_Po=-Delta_Po/2+U I_2. This follows by the product rule, e.g.
Delta(q f)=q Delta_S f+2 grad_1 f.

### Even P

For psi=n h,

    Delta_Pe = Delta_S+4da+4db,
    H_Pe = -Delta_Pe/2+U.

The dc terms cancel: the relevant directional derivatives are parallel to the
factor of the cross product being differentiated.

### Even D (the full three-component multiplicity system)

Define Q(x,y)=(x y^T+y x^T)/2-I(x.y)/3. Set

    psi=Q(q,q) f + Q(q,r) g + Q(r,r) h.

All three polynomial tensor factors are harmonic in R^6. Product differentiation
gives

    Delta_De = [ Delta_S+8da       2dc                 0             ]
               [ 4dc              Delta_S+4da+4db     4dc           ]
               [ 0                2dc                 Delta_S+8db  ],

and H_De=-Delta_De/2+U I_3. The factors of two depend on using the half-symmetrized
Q(q,r) specified above.

### Distance-coordinate form used by the searches

In (u,v,w),

    Delta_S = du^2+dv^2+2dw^2 +2/u du+2/v dv+4/w dw
              +(u^2-v^2+w^2)/(u w) du dw
              +(v^2-u^2+w^2)/(v w) dv dw,

    da = du/(2u)+dw/(2w),
    db = dv/(2v)+dw/(2w),
    dc = -dw/w.

Operator coefficients are on the left: du/u here means (1/u)du, never du composed
with multiplication by 1/u. For complete clarity, the extra terms B_L=H_L-H_S I
are

    B_Po = [ -du/u-dw/w          dw/w              ]
           [ dw/w                -dv/v-dw/w        ],

    B_Pe = -du/u-dv/v-2dw/w,

    B_De = [ -2du/u-2dw/w        dw/w                    0               ]
           [ 2dw/w               -du/u-dv/v-2dw/w        2dw/w           ]
           [ 0                   dw/w                    -2dv/v-2dw/w   ].

**Verification.** `sectors.py` differentiates every Cartesian tensor component
with the six-dimensional Laplacian. For every input column it checks the ten
independent quadratic Taylor monomials 1,a,b,c,a^2,ab,ac,b^2,bc,c^2: 370 exact
component identities. This suffices for an identity between order-at-most-two
operators with the displayed coefficients. It separately verifies the complete
scalar coordinate change with an unevaluated function f(u,v,w).
`out_sectors.txt` records all checks passing.

## 2. Search formulation, finite-type argument, and what the ranks mean

### No coefficient ansatz

For target multiplicity m_t and source multiplicity m_s, each entry of D is

    D_ij = sum_{alpha_u<=1, |alpha|<=N} d_ij,alpha(u,v,w) partial^alpha.

Each d is an arbitrary analytic germ. We impose no Cartesian lift, symmetry of
its coefficient functions, rational ansatz, polynomial degree in physical
coordinates, or commutation in place of intertwining. Only the chosen reduced
sector representation and differential order are fixed.

Since the coefficient of du^2 in every source system is -I/2, right division
by H_source gives a unique normal representative with alpha_u<=1. This removes
exactly D ~ D+A H_source and preserves the order cutoff. The equation is the
right remainder

    NF(H_target D)=0.

It is equivalent to H_target D=R H_source; R is not assumed equal to D.
`sectors.py` implements matrix Weyl composition and right division;
`jet_search.py` independently builds the coefficient equations by using

    h_beta partial^beta (d_alpha partial^alpha)
      = sum_{gamma<=beta} binom(beta,gamma) h_beta
          (partial^gamma d_alpha) partial^(alpha+beta-gamma)

and reducing each last monomial on the right. All coefficient expressions are
Laurent polynomials in u,v,w, expanded exactly by generalized binomial
coefficients at **(u,v,w)=(2,3,4)**. The principal metric is nondegenerate there:
its determinant for Delta_S is 195/256.

### Truncations and projections

For search parameters N,D, retain coefficient jets through

    degree(d_alpha) <= D-N+|alpha|.

For a residual derivative monomial beta, retain Taylor equations through

    degree <= D-N+|beta|-2.

These are safe equations: a missing input coefficient can first enter a retained
row only at the next degree or later. In fact, a contribution differentiating
d_alpha gamma times has |beta|<=|alpha|+2-|gamma|, hence the stated cutoff is at
most D-N+|alpha|-|gamma|. Right-normal-form coefficients are analytic at the base.
This safety argument also applies to matrix sources.

Partition columns into low jets (degree<=2|alpha|) and high jets. The printed
projected dimension is

    J_p = #low - rank_p(M) + rank_p(M_high).

**In every reported run, M_high has full column rank.** Thus J_p also equals
the full truncated nullity. This avoids the invalid inference that a generic
projected-kernel dimension modulo a prime is automatically an upper bound over Q.
Here full high rank modulo p proves full high rank over Q, so

    J_Q <= J_p.

Equivalently one can bound the full finite-jet kernel by its modular nullity.
All entries are rational, and denominators are units at the primes used.

### Why vanishing low jets suffices (orders <=3)

This additional argument upgrades the relevant zero counts from truncation
evidence to analytic upper bounds.

The order-(N+1) equations for the top coefficients form a conformal Killing
tensor system with an analytic matrix connection, modulo the source principal
quadratic. Source/target first-order terms affect only zeroth-order terms in
this top-coefficient system. Its prolonged highest-derivative symbol is therefore
that of the ordinary rank-N conformal Killing tensor equation, tensored with
Hom(C^m_s,C^m_t). At a nondegenerate metric point, linear coordinates turn its
quadratic into p_1^2+p_2^2+p_3^2 over C.

`finite_type.py` computes over Q the symbol map

    A(y,p) -> p.d_y A(y,p) mod (p_1^2+p_2^2+p_3^2),

where A has y-degree 2N+1 and p-degree N, represented with p_1-degree <=1.
The exact ranks are:

| N | derivative degree | columns | rank over Q | kernel |
|---|---:|---:|---:|---:|
| 0 | 1 | 3 | 3 | 0 |
| 1 | 3 | 30 | 30 | 0 |
| 2 | 5 | 105 | 105 | 0 |
| 3 | 7 | 252 | 252 | 0 |

Thus derivatives of the top coefficients of degree 2N+1 are determined by lower
ones; differentiating gives the same conclusion at every higher degree. If the
top coefficients vanish through degree 2N, all their derivatives vanish and
analyticity gives zero. Descend in differential order. Therefore the jets
of d_alpha through degree 2|alpha| inject the analytic intertwiner space for
N<=3. This is a finite-type argument; it does not assume that the actual
coefficients are polynomials of degree 2|alpha|, which would be false in these
coordinates with the matrix connections.

Consequently each reported J_p is an **exact computational upper bound over C
for analytic intertwiners near the base point**, modulo A H_source. Known exact
operators attaining the bound make the indicated dimensions exact. This is a
mathematical argument plus reproducible exact linear algebra, not a formal
proof-assistant certificate of the Python matrix builder.

### Parameters and counting convention

All counts below are cumulative order <=N. They count reduced multiplicity
operators for one magnetic copy (equivalently a covariant S-to-L multiplet),
not all independent choices of laboratory magnetic components. For S->P,
including independent output magnetic components would multiply by 3; for S->D,
by 5. For P->P the displayed count is on multiplicity space, with the constant
magnetic matrix suppressed; restoring arbitrary magnetic matrices multiplies
by 9. These magnetic operations are already generated on a fixed L by U(so(3)).
Identity is included for equal source and target. Constants are not subtracted;
only A H_source is quotiented out, as requested in the task.

The sampled coupling rows mean precisely:

| name | Z1 | Z2 | lambda | E |
|---|---:|---:|---:|---:|
| Z1 only | 2 | 0 | 0 | -3 |
| two nuclei | 2 | 3 | 0 | -3 |
| lambda only | 0 | 0 | 1 | -3 |
| helium | 2 | 2 | 1 | -3 |
| generic | 2 | 3 | 5 | -7 |
| helium, E=0 | 2 | 2 | 1 | 0 |
| generic, E=0 | 2 | 3 | 5 | 0 |

E=-3 is a rational fixed-energy test, not the physical helium ground-state
energy. No spectral or boundary conditions are imposed.

## 3. S-to-sector results and exact controls

The primary search uses p=65521, D=6 for N=1 and D=8 for N=2.
Every dimension in the following table is exact within the analytic/local
scope just stated: zero upper bounds are decisive, and `controls.py` plus
`extra_controls.py` verify independent exact lower bounds for all nonzero entries.

| couplings | S->Po <=1 | <=2 | S->Pe <=1 | <=2 | S->De <=1 | <=2 |
|---|---:|---:|---:|---:|---:|---:|
| Z1 only | 1 | 3 | 1 | 1 | 0 | 2 |
| two nuclei | 0 | 2 | 1 | 1 | 0 | 1 |
| lambda only | 1 | 3 | 1 | 1 | 0 | 2 |
| helium | 0 | 0 | 0 | 0 | 0 | 0 |
| generic | 0 | 0 | 0 | 0 | 0 | 0 |
| helium, E=0 | 0 | 0 | 0 | 0 | 0 | 0 |
| generic, E=0 | 0 | 0 | 0 | 0 | 0 | 0 |

For example the S->Po N=2 matrix has 2926 rows, 2538 columns, 2126 high columns;
helium has ranks 2538 and 2126. S->Pe has 1463 x 1269 with 1063 high columns;
S->De has 4389 x 3807 with 3189 high columns. All coupled S-to-sector order-2
runs were repeated at **p=65519**, with the same zero counts (`out_confirm.txt`).
One prime already gives the asserted upper bounds; the second is a consistency
check. Only one base point was used. The nonzero minors also imply these
zero results on a nonempty Zariski-open coupling set containing the sampled
points, and, by analyticity of the matrices in base point, on a neighborhood
of the sampled base. They do not prove the result for every Z1 lambda !=0.

### The mandatory controls really occur

For readability use derivatives in a,b,c. Factors of i can be restored to
momenta and angular momenta without changing spans or identities.

The momentum restrictions are

    grad_1 -> (2da, dc)^T,
    grad_2 -> (dc, 2db)^T,
    L1 = q cross grad_1 -> dc  (in the Pe factor n).

For the electron-1 Runge-Lenz operator choose the standard normalization

    A1 = -q Delta_1 + (q.grad_1) grad_1 + grad_1 - Z1 q/u.

Its S->Po restriction is

    [ -2c da dc - b dc^2 - 2da - Z1/u ]
    [  2a da dc + c dc^2 + dc         ].

A2 is obtained by exchanging (q,a,Z1,u) with (r,b,Z2,v), including exchange
of the two output rows. Both exact right-ideal identities are checked when
lambda=0, and the retained Taylor equations annihilate their coefficient jets.
The same direct jet test is performed for p2, L1, center-of-mass momentum,
and relative Runge-Lenz. Thus the controls test the search matrix, not just
an unrelated Cartesian calculation.

For lambda only set Q=q-r, R=(q+r)/2, A=Q^2=w^2,
B=R^2=(a+b+2c)/4, C=Q.R=(a-b)/2. Define

    dA=(da+db-dc)/4, dB=da+db+dc, dC=da-db.

The relative Runge-Lenz uses grad_Q=(grad_1-grad_2)/2 and Coulomb coefficient
-Z=lambda/2 in the normalized Hamiltonian -Delta_Q/2+lambda/(2|Q|).
In the (Q,R) vector basis its rows are

    FQ=-2C dA dC-B dC^2-2dA+lambda/(2w),
    FR= 2A dA dC+C dC^2+dC.

The (q,r) rows are FQ+FR/2 and -FQ+FR/2. Center-of-mass momentum is
grad_1+grad_2. The relative angular momentum J=Q cross grad_Q maps S to Pe
by dC.

Complete independent control families spanning the order-2 counts are:

| couplings | Po | Pe | De |
|---|---|---|---|
| Z1 only | p2, A1, L1 cross p2 | L1 | STF(L1 L1), STF(p2 p2) |
| two nuclei | A1, A2 | L1 | STF(L1 L1) |
| lambda only | Pcom, Arel, J cross Pcom | J | STF(J J), STF(Pcom Pcom) |

Here operators are restricted after composition. Symmetrization removes
ordering ambiguities for STF; all normalizations in the scripts are real
derivative conventions. `extra_controls.py` verifies all these identities
exactly and their reduced-jet independence modulo 65521, which proves
independence over Q and C. As a useful explicit D control,

    STF(L1 L1)|_S = (-b dc^2, dc+2c dc^2, -a dc^2)^T,
    STF(grad_2 grad_2)|_S = (dc^2, 4db dc, 4db^2)^T.

The named controls plus exact ranks are stronger than a numerical failure
to find solutions.

### P->P and the inexpensive order-three extension

`run_more.py` uses p=65521, D=6 for order 1 and D=7 for order 2.
The complete multiplicity-space dimensions are:

| couplings | Po->Po <=1 | <=2 | Pe->Pe <=1 | <=2 |
|---|---:|---:|---:|---:|
| Z1 only | 2 | 5 | 1 | 3 |
| two nuclei | 2 | 4 | 1 | 3 |
| lambda only | 2 | 5 | 1 | 3 |
| helium | 1 | 1 | 1 | 1 |
| generic | 1 | 1 | 1 | 1 |
| helium, E=0 | 1 | 1 | 1 | 1 |
| generic, E=0 | 1 | 1 | 1 | 1 |

Every bound is attained. Identity attains the coupled counts.
`pp_controls.py` verifies the complete exact control bases and their jet
independence: for nuclear controls, the odd-P basis through order two is
I, L1.L, h1, L1^2, with the additional (L1.grad_2)^2 in the free-electron case.
In a fixed-P representation L1.L has reduced order one, and L1.grad_2 has
reduced order one between the two parities, although their full Cartesian
orders are two. The even-P basis is I,h1,L1^2. At pair-only couplings replace
nuclear and spectator variables by (Q,R), h1 by the normalized relative
Hamiltonian, and L1 by Jrel. Thus this is also a control for sector operators
whose reduced order is lower than their full-space order.

For clarity the first-order reduced odd-P operator L1.L, in the real
L=q cross grad convention, is

    [ -2-c dc       -b dc ]
    [ a dc           c dc ],

and its even-P restriction is -1. Overall signs from p=-i grad are immaterial
here. In helium, both Po->Pe and Pe->Po have dimension zero through order two
at the same truncations. Cross-parity searches were not run for every other
coupling row.

The order-three extension was run for **S->Pe only**, p=65521, D=9:

| couplings | S->Pe, order <=3 |
|---|---:|
| Z1 only | 4 |
| two nuclei | 3 |
| lambda only | 4 |
| helium | 0 |
| generic | 0 |
| helium, E=0 | 0 |
| generic, E=0 | 0 |

Again these dimensions are exact in the stated analytic scope.
The 2948 x 2809 matrices have 2015 high columns of full rank.
`n3_controls.py` matches the nuclear control counts with
L1, L1 h1, L1 L1^2, and, for a free spectator, A1 cross p2.
The pair-only controls are the corresponding Jrel and free-COM versions.
No order-three S->Po or S->D classification is claimed.

## 4. First-order classification on R^6, with symbolic couplings

This part is exact for **all** complex Z1,Z2,lambda,E, with the usual local
interpretation away from singularities; it is not a sampled-parameter claim.
Write x=(q,r), U=V-E and S=xi.grad+c. Comparing the order-two and order-one
terms of HS=RH gives

    partial_i xi_j+partial_j xi_i = 2 omega delta_ij,
    c=2 omega+kappa,    R=S+2 omega,

in dimension six. Differentiating the conformal Killing equation gives
partial_i partial_j xi_k = delta_ik partial_j omega + delta_jk partial_i omega
- delta_ij partial_k omega; its compatibility in dimension >=3 makes omega
affine. Integrating gives every conformal Killing vector as

    xi=t+Omega x+d x+2(b.x)x-(x.x)b,
    omega=d+2b.x,

where Omega is an arbitrary skew 6x6 matrix. These are 6+15+1+6=28 parameters.
The final condition is

    xi.grad V+2 omega(V-E)=0.

There is no residual quantum term because Delta(2 omega)=0.

For each active Coulomb denominator sqrt(Q), its independent radical character
requires

    2 omega Q - (xi.grad Q)/2 = 0,

with Q=q^2, r^2, or (q-r)^2. The remaining rational character imposes
-2E omega=0. These character separations are valid for polynomial xi: the three
quadratic radicals are independent over C(x). An equality of analytic branches
also gives the algebraic identity after continuation.

For example Q=q^2 gives, after writing b=(b_q,b_r) and the off-diagonal rotation
block Omega_qr=B,

    d q^2 +3(b_q.q) q^2+2(b_r.r)q^2+r^2(b_q.q)
      -t_q.q-q.B r=0.

Its cubic terms force b_q=b_r=0, its quadratic and linear terms force
d=0, B=0, t_q=0. The other two Qs follow by orthogonal changes of the two
three-vector coordinates. Thus **any active Coulomb term excludes all dilations
and special conformal generators, even at E=0**. What remains is exactly the
Euclidean Killing algebra preserving every active quadratic and translation
kernel. There are no exceptional nonzero numerical ratios of the charges.

Let L1=q cross p1, L2=r cross p2, L=L1+L2, Pcom=p1+p2,
Jrel=(q-r) cross (p1-p2)/2 and Jcom=(q+r) cross (p1+p2)/2.
Overall factors of i do not affect the spaces.

| nonzero couplings (all others zero) | surviving vector fields | dimension of xi | dimension including constants |
|---|---|---:|---:|
| none, E=0 | all translations, rotations, dilation, special conformal | 28 | 29 |
| none, E!=0 | all 6 translations and 15 rotations | 21 | 22 |
| Z1 only | L1, L2, p2 | 9 | 10 |
| Z2 only | L1, L2, p1 | 9 | 10 |
| lambda only | Jrel, Jcom, Pcom | 9 | 10 |
| Z1 and Z2 | L1, L2 | 6 | 7 |
| Z1 and lambda | L | 3 | 4 |
| Z2 and lambda | L | 3 | 4 |
| Z1, Z2 and lambda | L | 3 | 4 |

E is arbitrary in every active-Coulomb row. For the free E=0 row the required
zeroth-order correction is 2 omega, up to the independent constant. In all other
rows omega=0 and the only zeroth-order term is constant.

`first_order.py` constructs all 28 CKV parameters and solves the polynomial
compatibility constraints over Q for every active mask, at both E=0 and E!=0.
Ranks are 0/7 (free), 19 (one active term), 22 (two nuclear terms), and 25
(any nucleus plus pair). It also checks the CKV equation and the quantum
correction signs directly. `out_first_order.txt` contains the complete output.
The active-mask reduction above is what makes this a symbolic all-coupling
classification rather than testing eight numerical potentials.

## 5. My independent view of the all-order theorem

### Full R^6 operators

For Z1 lambda !=0, I expect the finite-order local differential symmetry algebra,
modulo A H, to be generated by the three components of total angular momentum,
within a specified algebraic coefficient field. This expectation is consistent
with the exact first-order classification and the sector computations, but is
**not proved by them**. The field must be stated; extending an algebraic theorem
to every analytic or multivalued coefficient function at all orders needs a
separate argument. At decoupled couplings the much larger known Coulomb/free
algebras definitely occur.

Parity x->-x and, when Z1=Z2, exchange q<->r commute with H as pullbacks. On the
space of all local functions neither is a finite-order differential operator:
a differential operator cannot transport support to a different point. They
are therefore not counterexamples to a full-space differential classification.
Nor is parity a polynomial in the L_i globally: inversion distinguishes
opposite-parity copies with the same L, while L_i act in the same angular
representation on both copies. Exchange still changes triangle arguments
(u,v,w)->(v,u,w), so even fixing L and parity does not generally make exchange a
local differential operator in triangle variables.

### Fixed L and parity: an explicit extra differential operation

There is a concrete distinction at fixed L. Let

    B = n.(q cross grad_1+r cross grad_2),
    K = -B^2/(n.n).

B annihilates a,b,c and n itself. Its flow rotates q,r about their common normal;
rotation through pi sends both q and r to their negatives. On a fixed total-L
space, the corresponding body-axis generator has integer weights m=-L,...,L.
Consequently parity has the **finite differential representative**

    P|_L = P_L(K),
    P_L(m^2)=(-1)^m,  m=0,...,L.

The interpolation polynomial has degree L, so this operator has order <=2L
and rational coefficients involving n.n=ab-c^2. No square root is needed. For
example

    P|_{L=1} = 1-2K = 1+2B^2/(n.n),
    P|_{L=2} = 1-(8/3)K+(2/3)K^2.

`parity_check.py` verifies B(a)=B(b)=B(c)=B(n)=0 and
B^2 q=-n^2 q, B^2 r=-n^2 r by exact Cartesian differentiation. Thus the L=1
formula is -1 on q f+r g and +1 on n h for arbitrary triangle functions. The
general interpolation follows from the finite SO(3) representation. Its
coefficients depend on the triangle plane, not just on constant-coefficient
polynomials in the space-fixed L_i. This is a genuine sector differential
realization of parity, not a proposed global differential symmetry on all L
simultaneously.

On a sector with parity already fixed this operator is just +/- identity.
For generic coupled parameters I expect the fixed-L endomorphisms to consist
of magnetic matrices (generated by U(so(3))) and these parity blocks, with no
additional operation on triangle multiplicity functions. I expect no
intertwiners between different L or opposite parity beyond a zero operator.
The latter is a conjecture at high order, not a consequence of the L=0 theorem.
In particular, the absence of S->S symmetries alone does not logically exclude
S->P intertwiners.

Functions of n/|n| deserve attention, rather than being dismissed as
non-rotational coefficients. Multiplication by such a nonconstant function
usually generates first-order commutator terms with H. However the parity
construction shows how its derivatives can combine into a valid fixed-sector
operation. This is why a proof about full operators and a proof about fixed
sectors need different quotient ideals: the latter also has the fixed-Casimir
relation and angular representation identities.

### Adapting Steps A and B to T*R^6

A plausible algebraic field starts with Cartesian q,r and r1,r2,r12 and any
explicitly allowed extra radicals. Right division by one Cartesian second
derivative still supplies a trace-reduced representative. At a highest
coefficient homogeneity, the same free-shell transport and radical-character
projection as in the L=0 argument should isolate the nuclear and pair Coulomb
terms and eliminate quantum corrections in those characters.

Along a generic full-space free line, r1^2,r2^2,r12^2 and rho^2 have simple
roots. Unlike the planar L=0 lift, |q cross r|^2 is generically a quartic with
simple roots, not a square polynomial. Thus allowing its square root adds a
new character whose free-orbit behavior must be checked; the planar assertion
that the area itself is polynomial cannot simply be reused. The finite
coefficient-homogeneity hypothesis also needs to be established for the
chosen coefficient field.

The residue argument for an active nucleus and the pair should again impose

    Y(p1^2)=Y(p2^2)=Y(p1.p2)=0

on T=E, including E=0 on a generic complex free line. In six position dimensions
the corresponding three shears span **only a three-dimensional kernel**, not
all position directions. For independent p1,p2 this kernel is exactly that of

    (q,r) -> L=q cross p1+r cross p2.

So the correct descent is to a function f(p1,p2,L), not to a function of
momenta alone. The surviving L dependence is the expected symmetry algebra,
and is the principal new geometric difference from the L=0 proof.

A remaining pole argument would need to show that compatibility with the
nuclear and pair primitives removes momentum dependence at fixed L, leaving
polynomials in L modulo the energy shell. This has real new obstacles:

1. One needs a regularity/polynomiality theorem on the incidence quotient in
   (p1,p2,L), not the old momentum-only quadric argument. Apparent denominators
   in p or L and exceptional rank loci require justification.
2. In three spatial dimensions the single-particle angular momentum is a vector.
   The zero vector has codimension two at generic fixed p, rather than being
   the planar scalar angular-momentum divisor. Rational primitives can instead
   have denominators |q cross p|^2, whose complex isotropic divisor must be
   analyzed. Evaluating only at real parallel q,p misses this divisor.
3. f(L) must remain allowed: it has nontrivial momentum dependence through L,
   yet commutes with every potential. A condition stated as ordinary momentum
   independence before holding L fixed would accidentally exclude the answer.
4. Quantum reconstruction must identify the ordered polynomial in L_i and show
   that subtraction lowers coefficient homogeneity. Ordering corrections,
   source/target bundle connections and fixed-L parity cannot be swept into
   the scalar L=0 proof.

This is a route toward a proof, not a completed B2 argument. I have no full-space
counterexample candidate beyond the known decoupled controls. The explicit
fixed-L parity formula is the main constructive caveat to an overbroad
"polynomials in L only" sector claim.

## 6. Reproduction, outputs, and limits

All scripts and all retained outputs live in this directory. Use the requested
Python environment, from the repository root:

```sh
~/.venvs/sao/bin/python derivations/symmetry_full/codex/sectors.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/first_order.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/finite_type.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/parity_check.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/run_search.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/controls.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/extra_controls.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/run_more.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/pp_controls.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/run_confirm.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/run_n3.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/n3_controls.py
~/.venvs/sao/bin/python derivations/symmetry_full/codex/verify_results.py
```

The corresponding `out_*.txt` files preserve the runs. `results.json` collects
all **93** main rank records, including matrix sizes, ranks, high ranks,
projected dimensions, exact rational coupling values, base point, prime, order,
truncation and elapsed seconds. The four main sweeps report approximately
189+133+105+58 = **485 seconds** of elapsed compute, plus the separate short
symbolic/control and pilot/verification runs. No heavy all-order search was
attempted. The validation command checks all 93 records against the report and
repeats the Cartesian identities; it does not pretend to recompute all ranks.
`out_verification_rank.jsonl` is a fresh independent rerun of the helium
order-two odd-P matrix. Python-flint 0.9.0 and SymPy 1.14.0 were used.

| statement | status |
|---|---|
| displayed reduced S, Po, Pe, De systems | derived; exact Cartesian and coordinate-change checks |
| first-order R^6 classification, every coupling pattern and E | exact argument and symbolic CKV linear algebra |
| sampled S->Po, Pe, De dimensions through order 2 | exact computational bounds plus matching exact lower bounds |
| sampled Po->Po and Pe->Pe dimensions through order 2 | exact computational bounds plus matching exact lower bounds |
| helium Po<->Pe through order 2 | exact computational zero bounds |
| sampled S->Pe through order 3 | exact computational bounds plus matching exact lower bounds |
| finite-type injectivity for analytic reduced systems through order 3 | argument from prolonged symbol; symbol ranks verified over Q |
| full-space all orders with Z1 lambda !=0 | expectation only; no proof or counterexample here |
| arbitrary couplings with Z1 lambda !=0 at orders 2 and 3 | established on the indicated nonempty Zariski-open sets, not at all exceptional parameter values |
| all higher sector orders, other L, order-three Po/De | not computed; extrapolation only |
| fixed-L differential parity formula | explicit construction; L=1 Cartesian identities checked |

The modular computations do not by themselves identify rational bases of
arbitrary kernel elements. Instead the separately verified exact control
families attain every nonzero bound reported as a dimension. No bound is
claimed just from stability across truncations or primes; the finite-type
injectivity and full high-column ranks are essential parts of the reasoning.
Any all-order inference from these tables remains evidence, not a theorem.
