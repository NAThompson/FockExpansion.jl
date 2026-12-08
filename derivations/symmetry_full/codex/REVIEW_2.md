# Adversarial review of the full-space and fixed-sector proofs

Codex, 2026-12-06. Reviewed the draft `../README.md`, especially §§1–4 and §6,
against `INDEPENDENT_1.md` and the proof in `../../symmetry_all_orders/README.md`
([AO]). Line references below refer to the draft with Theorem 1 at lines 18–20,
Theorem 2 at 22–31, and equation (3.1) at 147. No commits.

**Theorem 1: co-sign with the corrections and supporting lemmas below.** I find
the full-space argument sound after making its genericity, denominator, and
polynomiality arguments explicit. These are supplied below; the conclusion
uses only `Z1 lambda != 0`, including at `E=0`.

**Theorem 2: dissent from the claim that the draft proves it.** The proposed
residue matrices in lines 142–145 are **identically zero on the required
constraint surface `L=0`**. They do not span the symmetric matrices. Thus (3.1)
does not follow, and the all-order fixed-sector/intertwiner conclusion remains
unproved by this argument. This is a counterexample to a proof step, not a
counterexample to the theorem. My independent low-order results still support
the conjectured classification in their stated scope.

The reproducible computation is `review2_checks.py`, with full output in
`out_review2_checks.txt`. It uses SymPy directly and imports none of Claude's
programs. The draft's referenced `../checks.py` did not exist when reviewed.

## 1. The decisive failure in Theorem 2

Set the origin of time at a generic collinearity and choose orthonormal axes in
the fixed plane. All the following parameters are complex. Write

    q1(0) = (A,0),       q2(0) = (B,0),
    p1    = (u,Bz),      p2    = (v,-Az),
    R = A^2+B^2,        S = Au+Bv.

This is the general planar configuration at a nonisotropic collinearity with
`L=q1 wedge p1+q2 wedge p2=0`. Take `R z S != 0`. For the free orbit
`qi(t)=qi(0)+t pi`,

    N(t) = q1(t) wedge q2(t) = -z t (R+S t),
    M(t) = q1(t) q1(t)^T + q2(t) q2(t)^T,
    M(0) = R e_x e_x^T,       M'(0) = 2S e_x e_x^T,
    N'(0) = -zR,             N''(0) = -2zS.

At a simple zero of `N`, the residue of `M/N^2 dt` is

    [M'(0) N'(0) - M(0) N''(0)] / N'(0)^3 = 0.

The same calculation applies after translating time to the other root. The
energy imposes only `u^2+v^2+R z^2=2E`; the cancellation holds for every energy,
including zero, and for generic orbits on each shell. It is not caused by an
exceptional momentum or a double root.

An explicit orbit is

    q1(t)=(1+t,2t),     q2(t)=(2+3t,-t),
    N(t)=-5t-7t^2,
    M(t)=[[5+14t+10t^2, -t^2],[-t^2,5t^2]].

Both matrix residues, at `t=0` and `t=-5/7`, vanish exactly. Here `L=0`,
`pi=p1 wedge p2=-7 != 0`, and `E=15/2`. The script also checks an `E=0`
example with `pi != 0`.

Consequently the residue condition in the draft imposes **no restriction** on
the constant tensor `h_ab(n)` along these orbits. The in-plane integrand has no
residue at infinity either, since it is `O(t^-2)`. The draft appears to need
an additional obstruction, such as polynomiality in the momenta of `kappa`;
mere rational integrability along each constrained line cannot supply (3.1).
Sampling arbitrary planar free orbits without imposing `L=0` would test a
different statement.

There is a potentially useful separate observation at **E=0**. Assuming the
preceding scalarization is justified, `D kappa = Q(q) mod T`, where `kappa` is
polynomial in the quotient momenta and `Q` is the displayed quantum source,
independent of them. `D` raises momentum degree by one, and the ideal `(T)`
is homogeneous of degree two. Comparing momentum degree zero gives `Q=0`.
Varying triangle shape at a fixed plane then gives (3.1). This offers a repair
for this particular step at zero energy; it does not repair arbitrary `E`,
because `(T-E)` has a nonzero constant term. I am not claiming a completed
replacement proof of Theorem 2 here.

## 2. Theorem 1: the character and residue steps

### 2.1 Coefficient field, homogeneity, and the quartic

Interpret the result locally on branches of the algebraic coefficient field,
away from coefficient poles, with identities in its differential-operator
ring. Complexification is essential: the null divisors used in B2 are complex
divisors, not just real collinear configurations.

The five square classes are independent. One practical proof is to specialize
to a free line for which the five radicands have simple, pairwise disjoint
roots. Every nonempty product is then nonsquare. Since a polynomial that is a
square in the rational function field is a square polynomial up to a constant,
such a specialization also certifies independence over `C(q)`.

My script uses `q1=(1,4,2), q2=(3,1,5), p1=(1,2,3)`, and checks:

* `p2=(3,2,1)`, `E=14`: degrees `2,2,2,2,4`;
* `p2=i(3,2,1)`, `E=0`: degrees `2,2,2,1,4`.

All five polynomials are squarefree and pairwise coprime in both cases.
Rescaling the first momentum pair reparametrizes the line and gives existence
on every nonzero energy shell. Nonvanishing discriminants and resultants give
the required dense open sets. On the shell this justifies eliminating **all**
nontrivial characters, including the area character. The quartic need not
define a rational curve: its simple branch roots alone give the valuation
contradiction. One must first project to each character; it is that component's
square whose valuation is odd.

Add the omitted homogeneity statement from [AO]: every coefficient has a
Laurent expansion under `q -> t q` with a largest integral degree. Here
`r1,r2,r12,rho` have degree one and `w3` degree two. Rationalizing denominators
expresses the field as a sum of radical monomials times rational functions of
`q`, which proves the assertion. The expansion can have an infinite lower
tail; the final induction does not require a finite Laurent polynomial.

### 2.2 B1

I accept the Cartesian graded equations and their signs. In particular the
degree `d-2` term is `+ (i/2) Delta_q s0` with the stated symbol convention.
Character projection removes this term from the nuclear and pair equations.

For the rational top symbol, the identities for `tau`, `P`, and the residue
at infinity are the same scalar identities as [AO]. They do not depend on
the spatial dimension. `a != 0`, `v^2 != 0`, and simple roots hold on dense
open subsets of every shell, including the zero-energy shell. The nuclear
character uses only `Z1 != 0`; the pair character uses only `lambda != 0`.
There is no cancellation involving `Z2`, even when charges are equal or
special complex numbers. The resulting three shear equations are valid.

## 3. Theorem 1: descent, poles, and the two null directions

### 3.1 Rational descent, not just a dimension count

Over the function field of `M_E`, consider the linear map

    A_p : C^6_q -> C^3_L,    q -> q1 cross p1 + q2 cross p2.

For independent `p1,p2`, it has rank three: the two image planes
`p1^perp,p2^perp` together span `C^3`. The three shear vectors
`(2p1,0), (0,2p2), (p2,p1)` are independent and lie in its kernel, hence are
the entire kernel. Choose a nonzero minor and a rational linear section of
`A_p`; this gives coordinates `(L,t1,t2,t3)` on the `q`-fibre over a dense
open momentum set. In these coordinates the shears span the translations in
the three `t` variables. In characteristic zero their rational invariant
field is exactly `C(M_E)(L)`. This proves the claimed rational descent.

### 3.2 Denominators of f and k

Choose a lift `f=A(p,L)/B(p,L)` off the shell, with `B` nonzero on the shell.
After substituting `L=L(q,p)`, clear a common coefficient denominator `G(q)`
of `s0`. The numerator of `s0-f` vanishes on the irreducible shell, so is
divisible by `T-E`. Polynomial division in a Cartesian momentum coordinate
then gives

    s0 = f + k(T-E),

with no new momentum denominator: the poles of `k` are contained in
`G(q) B(p,L)=0`. This is the denominator lemma needed in line 83. It avoids
assuming that `f` is polynomial before B2 proves it.

For the divisor `D1={ell1.ell1=0}`, on the open set
`p1^2 != 0`, `pi^2 != 0`, the projection to `(p,L)` is dominant on both
geometric null branches: the fixed-`(p,L)` line of possible `ell1` intersects
both null directions. Its projection to `q` is also dominant. Thus neither
an arbitrary nonzero `G(q)` nor `B(p,L)` contains a generic branch of `D1`.
The same is true for the pair divisor. Branches of the coefficient cover are
unramified at a generic point used here; in particular `r1 != 0` there.
This establishes the required generic regularity of `s1_1-k V1`.

The Coulomb primitive in line 79 is correct. With `u` constant along the
free flow,

    D [ ((q1 cross u).ell1)/(ell1^2 r1) ] = -(q1.u)/r1^3.

Uniqueness follows from the same odd-character obstruction on a generic free
line, now over the localized rational field. No unmentioned logarithm can be
added within that character and coefficient class.

### 3.3 B2 really reaches both null lines

At fixed `(p,L)`, the allowed `ell1` satisfy

    ell1.p1=0,       ell1.p2=L.p2,

so form an affine line with direction `pi`. If `p1^2 pi^2 != 0` and
`L.p2 != 0`, this line meets the two null lines of the nondegenerate plane
`p1^perp` at distinct, nonzero points. These two vectors are independent.
For example, with `p1=e_x,p2=e_y`, they are `(0,L_y,+i L_y)` and
`(0,L_y,-i L_y)`.

The shear `q1 -> q1+alpha p1` leaves `p,L,u,ell1` unchanged. It extracts
`(p1 cross u).ell1=0` at both intersections, which indeed forces
`p1 cross u=0`. The analogous argument for `q=q1-q2`, `v=p1-p2` uses
`(q cross v).(p1+p2)=2L.(p1+p2)` and the same direction `pi`.
All the extra inequalities are generic open conditions, not additional
hypotheses of the theorem.

Derivatives of an extension of `f` off `M_E` are harmless: changing it by
`(T-E)g` changes `partial_p1 f` by `p1 g`, and changes the pair derivative by
`v g`, on the shell. Their cross products therefore do not change.

## 4. Theorem 1: momentum rotations, polynomiality, and induction

### 4.1 A proof of the Lie algebra claim

Let `J_i` be the three standard skew matrices on `C^3`, and set

    P=[[1,0],[0,0]],     Q=(1/2)[[1,-1],[-1,1]].

The initial generators are `P tensor J_i` and `Q tensor J_i`. Antisymmetrizing
their mixed commutators in `i,j` produces `{P,Q} tensor [J_i,J_j]`.
The three symmetric matrices `P,Q,{P,Q}` span `Sym_2`. Symmetrizing produces
`[P,Q] tensor {J_i,J_j}`; these anticommutators span `Sym_3`. Consequently the
generated space is

    (Sym_2 tensor so(3)) + (so(2) tensor Sym_3) = so(6),
    dimension 9+6=15.

The independent exact closure computation also returns 15. `SO(6,C)` is
transitive on each nonzero-norm shell, and on the nonzero part of the null
cone. At `E=0` the vertex is a separate orbit, so replace “transitive on
M_E” by “transitive on its dense nonzero orbit.” A rational invariant is
constant on this orbit; there is no function supported just at the vertex.
Thus `f=P(L)` is justified for every `E`.

### 4.2 Rational P is polynomial: supply a section

Surjectivity of a morphism alone is not a sufficient explanation for the
draft's pullback claim. Here there is a particularly simple stronger fact.
Fix a generic numerical `q` at which `s0`'s coefficients are regular and

    det I(q) = (q1^2+q2^2) (q1 cross q2)^2 != 0.

For `A:p -> L(q,p)`, `A A^T=I(q)`. Hence `ker A` is a nondegenerate
three-dimensional quadratic space. Put `p0(L)=A^T I^-1 L`; choose isotropic
vectors `e,f` in `ker A` with `e.f=1`. Then the **polynomial section**

    p(L) = p0(L) + e + [E - p0(L)^2/2] f

satisfies `A p(L)=L` and `T(p(L))=E`. Therefore
`P(L)=s0(q,p(L))` is polynomial. This works unchanged at `E=0`.
Homogeneity under `q -> t q` now says that this nonzero polynomial is
homogeneous of degree `d >= 0` in `L`.

### 4.3 Reduction, ordering, and uniqueness

Right division by the monic Cartesian second derivative is unique and cannot
raise coefficient degree: constant kinetic and energy terms preserve it,
while `V` and derivatives of `V` lower it. More precisely, the degree-`d`
component of the remainder is the polynomial remainder of the degree-`d`
symbol modulo `T-E`; that remainder may vanish and reveal lower-degree terms.

Choose a PBW ordering for the homogeneous polynomial `P(L)`. A product of
`d` angular generators has coefficient degree `d` in its ordinary commuting
symbol; each differentiation of an earlier coefficient lowers the degree.
Thus the top coefficient-degree symbol of the ordered operator is exactly
`P(L)`. Subtraction followed by reduction lowers the integer degree strictly.
Since every nonzero reduced symmetry has nonnegative top degree, this process
terminates despite any infinite lower Laurent tail of the coefficients.

For uniqueness use the highest PBW part of a putative relation in `AH`.
The independence of `L` from the shell, established by the section above,
excludes its divisibility by `T-E` (or by `T` for differential-order symbols).
Thus the enveloping algebra action is faithful modulo `AH`, and its order
filtration has dimensions `binomial(n+3,3)`. Noncommutative polynomials as
expressions are not unique; uniqueness is correctly stated only in `U(so(3))`.

## 5. Theorem 2: which earlier steps can be retained?

### 5.1 Along-quotient calculus and the frame

The formula in lines 110–112 is correct if the derivatives really mean
**at fixed quotient momentum xi** and `h_S` is the full scalar quotient
symbol, including its first-order kinetic term. It follows by applying the
product rule to each `a_alpha(q) partial_r^alpha phi`. It is not the ordinary
Cartesian Weyl composition formula with `p` held fixed. The transport after
subtracting the right-hand composition is the full free Hamiltonian flow on
`C`, including the evolution of `xi`.

The relations `D Y=i Y c1` and `Y c0=-Delta Y/2` have the right signs.
For a square covariant frame, substitution `s=lambda Y` cancels the matrix
connection in the transport term. The remaining connection terms have trivial
Coulomb radical character, so the scalar nuclear/pair projection is credible.
A full displayed derivation would make this much easier to audit.

There is a presentation gap at line 113: **one fixed parity does not have
2j+1 multiplicity columns**. For integer `j>=1`, the two parity multiplicities
are `j+1` and `j`; at `j=0` they are 1 and 0. Inverting the full square matrix
requires both parities. This can be repaired at the level of along-quotient
rows by explicitly adjoining zero columns for the absent parity and zero
columns for `R`: `H_j` is block diagonal in parity. One must not silently
assume the original full operator satisfies its intertwining identity on the
other parity. The square frame spans the irreducible angular representation
on the free configuration orbit and is invertible generically, not at every
configuration.

The converse “every row lifts to an R6 differential operator” also deserves
a lemma. Quotient derivatives lift using the inverse Gram matrix of the
distance gradients. A finite collection of angular derivatives separates
the finitely many independent covariants on an orbit; inverting a nonzero
jet minor gives rational coefficient extraction operators. These provide
the needed local lifts over `F6`, including lifts of the final row `A`.

### 5.2 B1 does not require an absolute Hamiltonian field of lambda on C

I do not regard the non-invariance of `lambda` as a fatal objection. If two
extensions differ by `sum a_i L_i`, their brackets with a rotation-invariant
function `G` agree on `C`, since `{L_i,G}=0`. The functions used in B1 are
`T,a,b,c,Q1,B1` and their free derivatives, all rotation invariant. Applying
`D` is also well-defined because its flow preserves `C`.

The proof should state the commutator identity **on these test functions**,
rather than claiming an unambiguous Hamiltonian vector field for a general
non-invariant function on a coisotropic surface. Extra rotation terms in an
extension of `[D,Y]` vanish on exactly those tests. This is sufficient for
the scalar residue calculation.

### 5.3 Descent and the remaining plane orientation

On the open set `pi^2 != 0`, the shear fibre is three-dimensional and the
oriented normal is, up to the chosen sheet, `pi/sqrt(pi^2)`. The area radical
is a rational function along a free orbit times this constant square root.
Thus allowing the surviving area character really does leave an algebraic
momentum function on this double cover. The nuclear and pair B2 equations
only remove the in-plane momentum dependence; they cannot remove the plane
normal. This distinction from Theorem 1 is valid.

The stated `gl(2)` action on a fixed nondegenerate plane has a dense orbit on
the energy shell. At zero energy it is not transitive on the entire slice:
there are smaller null strata. The required statement is transitivity on the
open independent-momentum stratum. In planar null coordinates it is the
standard action on `(z,w)` preserving `z.w=2E`; at `E=0`, `pi != 0` excludes
the `z=0` and `w=0` strata. Rational invariance suffices. The conclusion
`lambda0=F(n)` and shifted coefficient degree zero is consistent with these
qualifications.

The displayed inertia decomposition is also correct. Only `h_nn=0` is
automatic, however, **not** `h_{n dot}=0` as written at line 143. For example,
with `j=0`, `F(n)=n_x`, at `n=e_z` one has `h_zx=1/2` under
`zeta_a=(e_a cross n).partial_n`. Mixed components do not contribute to the
block diagonal inertia inverse, so correcting this sentence does not fix or
worsen the decisive zero-residue problem in §1 of this review.

## 6. Solving (3.1), conditionally

If (3.1) is independently established, the proposed classification of its
solutions is credible and can be made an all-`j` argument, rather than a
check through `j=3`.

First justify global regularity before invoking Peter–Weyl. `F` is initially
a rational function on the complex sphere and may have real poles. Choose a
regular real point; the real sphere is Zariski dense. Along every great circle
through it, `k''+2k' J_a=0` has entire solutions for every initial 1-jet.
Uniqueness extends the rational solution across any apparent poles on that
circle. These circles cover the real sphere; overlapping regular patches
give a consistent analytic extension. Only then is a smooth, global
Peter–Weyl expansion justified.

The Casimir equation for `Phi` selects angular spin `j`. Retain the free
left magnetic multiplicity: `F` is a **row**, so “two solutions” means two
weight patterns, each with `2j+1` arbitrary magnetic coefficients. It does
not mean that the complete row-valued solution space has dimension two.

In a dual weight convention, the remaining block is equivalently a matrix
`A` satisfying

    [J3,A]=0,       [J_+^2,A]=[J_-^2,A]=0.

The first equation makes `A` diagonal. The nonzero ladder coefficients give
`c_(m+2)=c_m` for all `-j <= m <= j-2`. Thus there are two patterns for every
integer `j>=1`, represented by `1` and `(-1)^m`, and one for `j=0`. The other
quadratic relations impose no further conditions. This proves the stated
recurrence for arbitrary `j`; my independent exact checks verify these
weight blocks through `j=8`. Phases in the `|m,-m>` notation must be fixed
consistently with the dual representation.

The corresponding row solutions are `F(n)=c+c' D(R_n(pi))`. Rotation by pi
about the triangle normal sends `(q1,q2)` to `(-q1,-q2)`, so
`D(R_n(pi))Y_i=epsilon_i Y_i`. This is exactly the parity operation already
represented differentially by `P_j(K)` in `INDEPENDENT_1.md`. On a fixed
parity it is `+1` or `-1`, absorbed into the magnetic polynomial in `Lhat`.
On both parity blocks the two magnetic polynomials are independent. Burnside's
finite-dimensional irreducibility argument gives all constant magnetic
matrices from `U(so(3))`.

This conditional solution does not rescue the proof: the draft has not
established its premise (3.1) at arbitrary energy.

## 7. Statements, controls, and scope

1. **Fixed-parity conclusion.** The proposed form
   `S psi=(AH+P(Lhat))psi` is the correct conjectural formulation on a
   nonzero fixed-`(j,parity)` input sector, allowing arbitrary magnetic
   output components. It is compatible with `P_j(K)` and does not lose
   parity. Do not identify different magnetic `m` copies as “different
   sectors”: angular momentum operators intertwine those copies.

2. **Reduced intertwiners.** For operators on multiplicity functions with
   magnetic components suppressed, the expected same-sector answer is
   `AH_source+kappa I`, and the expected different-`(j,parity)` answer is
   `AH_source`. These follow from the stronger angular statement if proved,
   using the lifting lemma and covariant independence. Calling them
   “equivalent” without qualification is too strong: the first statement
   allows arbitrary rational angular dependence in `F6`, whereas a reduced
   intertwiner between two fixed finite angular types does not. The draft
   needs an argument excluding or controlling infinite angular expansions
   to obtain the converse implication. Angular projection of a rational
   coefficient need not stay in the stipulated algebraic field.

3. **The [AO] claim.** As a proposed theorem, the `j=0` conclusion would
   indeed contain [AO]: invariant quotient differential operators over `F`
   lift over `F6`, and `P(Lhat)` acts as a constant there. Theorem 1 alone
   does not supply this, since a lifted quotient symmetry need only be a
   symmetry on invariant input functions. Given the failed sector proof,
   “contains the F-theorem” currently describes an intended implication,
   not a newly justified extension of the already established [AO] result.

4. **Nonempty sectors and operator class.** State `j` is a nonnegative
   integer and omit the empty odd-parity `j=0` sector. Specify finite-order
   differential operators, local algebraic branches, and identities for
   arbitrary test functions in the indicated sector, not just a physical
   eigenspace. Specify `R`'s coefficient class, or explain that monic
   quotient division replaces it by one over the same field. No analyticity
   or regularity at collision, collinearity, or the cone vertex is assumed
   of the original coefficients; only the generic regularity proved above
   can be used. These results do not classify arbitrary analytic coefficients
   at all orders.

5. **Decoupled controls.** I found no wrongful exclusion of the known
   symmetries by Theorem 1's method. With only a nuclear term, B1 gives just
   the nuclear and total free shears, not the three independent shears needed
   for descent to total `L`. Nuclear Runge–Lenz has top symbol
   `(p1 cross ell1)_k`; taking its momentum derivative at fixed `ell1`
   makes the numerator in the primitive exactly `q1_k ell1^2`, so the null
   pole cancels and the correction is `-Z1 q1_k/r1`. This identity is checked
   independently. Individual angular momenta, spectator momenta, separated
   energies, relative Coulomb symmetries and COM symmetries survive their
   respective active-character constraints. My TASK 1 controls separately
   verified their actual reduced intertwining identities.

6. **The control table overclaims.** The phrase “leaves exactly the known
   algebras” is not proved by the displayed necessary conditions. Also a
   separated electron's energy is not fixed by fixing the *total* energy.
   Its Runge–Lenz brackets contain that varying central energy; writing
   `so(4)` literally requires an additional one-electron energy restriction
   and normalization. The free `E=0` case includes conformal symmetries,
   while free nonzero energy has a different algebra. Present the table as
   surviving known generators/checks unless a separate classification is
   supplied. These issues do not undermine Theorem 1 for nonzero nucleus
   and pair couplings.

7. **Degeneracies.** The local, fixed-energy argument correctly avoids
   relying on bound-state degeneracies. The sentence “Helium has none”
   should be narrowed to the example actually used: the nondegenerate
   ground state has no degenerate P partner. That example excludes neither
   a local singular operator nor one annihilating that state.

## 8. Reproduction and final disposition

Run from the repository root:

```sh
~/.venvs/sao/bin/python derivations/symmetry_full/codex/review2_checks.py
```

The retained output records: simple/disjoint radical roots at nonzero and
zero energy; the rank-three shear kernel; a 15-dimensional Lie closure;
both null directions; the **zero constrained residue family**, including an
`E=0` example; the conditional representation blocks through `j=8`; and the
Coulomb primitive/Runge–Lenz cancellation. These are targeted exact checks,
not a computation of every symmetry or a substitute for the general lemmas.

**Disposition:** co-sign Theorem 1 with the explicit lemmas and wording
corrections in §§2–4 and §7 above. Dissent from the current proof of Theorem 2
because its essential residue-spanning assertion is false on `C`. Keep the
general fixed-sector/intertwiner theorem as a conjecture pending a replacement
for that step; retain the independent low-order certificates with their
existing coupling/order/analytic scope. No counterexample to either theorem
is asserted here.
