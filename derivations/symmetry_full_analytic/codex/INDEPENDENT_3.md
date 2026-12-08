# TASK 3: independent attempt at Theorem 2′

Codex, 2026-12-06. This text and its scripts were developed without reading
any analytic README text titled Part 2, or `../ktop.py`. I read the Part 2
instructions in `../COLLAB.md`, analytic README §6, my `REVIEW_2.md`,
`../../symmetry_full/README.md` §3 and its audit, and the earlier scalar
analytic argument [SL]. The sector operator formulas used below are from
`../../symmetry_full/sector_operators.py`; the jet builder is new. No commits.

## Position

**The coordinator's route works, with qualifications made explicit below.**
It supplies the homogeneous AND inhomogeneous statement needed in §6 over
the allowed field, and the same-sector additive-extension argument extends.
Thus I accept Theorem 2′, conditional on the audited algebraic sector proof
[SF §3] and the scalar finite-type/de Rham inputs already accepted in [SL].
This is a written proof, not a proof-assistant verification. None of the
finite computations establishes the all-order theorem on its own.

The particularly important qualifications are:

* The KS/CKT step is on the **homogeneous null cone**, modulo T. It does
  not identify the energy shell with a flat constant-energy shell.
* Weight zero means polynomial in the base cotangent variables with
  analytic coefficients **locally on the specified algebraic cover**.
  It does not initially mean polynomial coefficients in w. Scalar FT is
  what proves the latter for homogeneous solutions.
* Dividing the momentum multiplier means inversion of an injective
  finite-dimensional coefficient map over a function field. Arbitrary
  rational flat CKTs cannot be divided to produce polynomial symbols.
* The matrix frame needs both parity blocks. A selected block is inserted
  using a projector. Reflection does not remove the N-odd solutions when
  coefficients analytic on an N-branch are allowed.
* Inhomogeneous descent is proved by applying the **scalar constant-
  coefficient FT identities after multiplication**, not by asserting that
  a finite-dimensional homogeneous solution space automatically gives
  descent of arbitrary forced equations.

## 1. Coordinates, fields, and the frame

Put

    x=q1², y=q2², z=q1·q2, N²=xy−z², r=x+y,
    F0=C(x,y,z,N),
    F=C(r1,r2,r12,N,rho),
    r1²=x, r2²=y, r12²=x+y−2z, rho²=r.

Thus N=w3/2 in [SF], and this F is precisely the permitted triangle
field. F embeds in F6. In x,y,z coordinates the homogeneous top systems
will actually have all their solutions over F0. Changing derivatives to
distance coordinates uses only the already permitted r1,r2,r12.

Work first on a generic regular open set: N r r1 r2 r12 != 0, with
additional homogeneous algebraic denominators inverted if a chosen
coefficient minor requires them. All these localizations keep the same
function field. A smooth affine finite cover with function field F can
be chosen by adjoining the displayed radicals and removing their branch
and polar divisors. There is no adjoined half-integral angular weight,
no square root of N, and no fourth root from a scalar wavefunction gauge.
This is a symbol argument; it does not need the gauge sqrt(w3).

For spin j let Y be the full (2j+1)-square polynomial covariant frame,
including both parities, and let I_S inject the selected parity columns.
For a matrix top symbol sigma:S→S′ set

    lambda = Y′ I_S′ sigma I_S^t Y^(-1).

This notation means that the rectangular symbol is extended by zero on
the omitted input/output columns. It is an SO(3)-equivariant element of
Hom(V_j,V_j′), with coefficients polynomial in horizontal momenta. It
has the appropriate left and right parity projectors. The frame is
invertible rationally on the free-orbit locus, as proved in the audit.

The identities D Y = i Y c¹ and D Y^(-1)=−i c¹Y^(-1) cancel both
connection terms. Consequently the top twisted equation is exactly

    D lambda = 0 mod T on C={L=0},                         (1)

and a forced top equation becomes D lambda=F_lambda mod T. This statement
is about homogeneous momentum symbols; the subprincipal scalar kinetic
terms cancel in the top commutator. The Hamiltonian derivative includes
its momentum derivative, as in the audited correction to [SF].

On C the normal n=(q1×q2)/N is free-flow constant. Fixing n=e3 reduces to
planar q1,q2 with the single constraint

    J=q1∧p1+q2∧p2=0.

Conversely the planar restriction determines lambda by SO(3)
equivariance. The stabilizer is SO(2). In a constant SO(2) eigenbasis each
matrix entry is a function lambda_m of integral weight m, with
|m|≤j+j′. This is the precise meaning of part (a).

For the requested sectors the allowed representation weights on the
selected columns are

    S:{0}, Po:{−1,1}, Pe:{0}, De:{−2,0,2}.

The matrix weights are output weight minus input weight. These smaller
sets, rather than all weights in V_j, matter for the dimension counts.

## 2. The KS step and polynomiality in momentum

Write planar q1=(a,b), q2=(c,d), and choose

    w=(a²+b²−c²−d², 2(ac+bd), 2(ad−bc)),
    r=a²+b²+c²+d².

Then w·w=r². If B=dw/dq and Zq is the infinitesimal common plane rotation,

    B B^t=4r I3,   B^t B+4(Zq)(Zq)^t=4r I4.

Thus, for r!=0, B^t maps base covectors bijectively to J=0 covectors:

    p=B^t xi,       xi=Bp/(4r),
    T=|p|²/2=2r |xi|².                                  (2)

These are polynomial/rational identities, not an appeal to real
positivity. They hold on the complex open set in question.

For fixed q, this is a linear isomorphism of the THREE momentum
variables. Therefore a homogeneous degree-h polynomial on J=0 is a
homogeneous degree-h polynomial in xi, and conversely. If it has plane
weight zero, the coefficients descend locally through w to analytic
functions on a branch of the algebraic cover. No invariant-theory claim
about a polynomial ring in w is needed at this stage.

A subtlety about complexification: the invariant field of the planar
rotation is F0, not just C(w). The trace r satisfies r²=w·w. The complex
Hopf quotient remembers this branch. On the real locus r>0 selects it;
in the complex argument it belongs to the specified finite cover. In
particular (2) does not quietly discard the |w| radical.

On the null cone, Hamiltonian reduction of the FREE flow gives

    D = 4r xi·partial_w mod |xi|²                         (3)

on invariant functions. The term involving derivatives of r is
proportional to |xi|². This is the required conformal cancellation.

**Energy warning.** At T=E the equation is
|xi|²=E/(2r), and that derivative-of-r term is generally nonzero.
Equations (1)–(3) prove the homogeneous top-symbol result, with T=0,
regardless of the E in the full operator. The later additive-extension
proof uses the actual T−E shell by a different argument.

## 3. Multiplication, algebraicity, and the exact field

If m>0 choose P_m=(p1x−i p1y)^m; for m<0 choose
P_m=(p1x+i p1y)^|m|; P_0=1. It has opposite plane weight and D P_m=0.
Set

    mu_m=P_m lambda_m,        h=k+|m|.

This has weight zero and is polynomial of degree h in the horizontal
momenta, hence in xi. Equations (1)–(3) imply

    xi·partial_w mu_m = 0 mod |xi|².                     (4)

The scalar FT theorem in [SL] implies that its reduced coefficients are
polynomials in w. One may use the elementary bound 4h+2 from [SL]; no
new sharp all-rank classification is necessary here.

Multiplication is injective in the relevant quotient. Over the generic
q coefficient field J removes one linear momentum variable and T
becomes a nondegenerate rank-three quadratic form. Its quotient ring
is a domain, including when T=0. The linear factor p1x±i p1y is not
identically zero in that quotient. Thus multiplication by P_m is
injective on reduced degree-k symbols.

There are two equivalent ways to divide back correctly:

1. In the domain's fraction field take the quotient and use uniqueness
   of the reduced polynomial symbol known to exist.
2. Regard multiplication followed by trace reduction and (2) as an
   injective matrix between finite-dimensional coefficient spaces.
   Choose a nonzero maximal minor. Its inverse gives a rational left
   inverse on a generic open set.

The second is more useful for inhomogeneous equations. It proves that
lambda_m has rational coefficients in the planar Cartesian q, since
mu_m is polynomial in w and xi and both are rational in q,p. Returning
through the rational Y frames makes sigma rotation invariant. The
rational SO(2)-invariant field of two planar vectors is
C(x,y,z,N), so sigma's x-coordinate coefficients lie in F0.

This proves more than finite monodromy: **all homogeneous K_k solutions
are over F0 in x,y,z**, for every fixed sector pair and every k. In
particular a basis of the actual homogeneous solution space and its
prolonged jets is algebraic over the permitted field. An independent
jet minor provides an algebraic inverse on a regular open set. This
is a frame for the compatible solution system, not merely for the
underlying matrix bundle.

Poles of the inverse minor do not spoil this argument. The theorem
needs a generic regular open set and coefficients in F, whose elements
may have poles. We shrink that open set, without enlarging its function
field, and finally use analytic uniqueness at the original base point.
We do not allow momentum poles in the recovered symbol. That is exactly
what the injective coefficient-map formulation controls.

## 4. The forced equation: the part not implied by homogeneous algebraicity

Apply the SAME transformation to

    twisted_CKT_k(sigma)=F_k.

For each weight it gives the scalar inhomogeneous equation

    xi·partial_w mu_m = G_m mod |xi|²,
    G_m = transformed(P_m F_lambda)/(4r).                (5)

All operations are linear differential or coefficient operations over
F. In particular G_m remains polynomial in xi. If F_k has regular
algebraic coefficients on our chosen affine cover, so does G_m after
inverting finitely many indicated denominators. The same is true with
coefficients in an iterated-primitive monodromy filtration.

Scalar FT supplies constant-coefficient identities

    partial_w^alpha mu_m = Q_alpha(partial_w) G_m,
    |alpha|=N_h,                                        (6)

for the reduced coefficients. These identities give exactly the
integration argument of [SL ST], now applied to mu_m. Multiplication by
P_m and the algebraic left inverse commute with continuation and loop
actions on this cover.

Explicitly, let P_l denote functions killed by every product of l+1
monodromy differences. The ring of regular algebraic functions on the
cover is P_0. If the forcing coefficients are in P_l, (6) puts all
order-N_h derivatives of mu_m in P_l. Integrating derivatives on the
universal cover gives mu_m in P_(l+N_h). The left inverse gives the same
conclusion for sigma. It also gives continuation along every path of
the chosen open set. Descending in differential order proves finite
nilpotence of the augmentation ideal on the full finite-dimensional
intertwiner space. The full intertwining identity continues, not only
the necessary top equations.

If sigma is single valued and its forcing is algebraic, mu_m is single
valued too. Starting with (6), descend in derivative order. Each closed
regular algebraic one-form which has a single-valued analytic primitive
has zero periods; degree-one algebraic de Rham comparison on the smooth
affine cover gives an algebraic primitive, differing from the given one
by a constant. Thus all coefficients of mu_m are regular algebraic and
the left inverse puts sigma over F. Descending in operator order gives

    fixed analytic intertwiners have coefficients in F. (7)

This proves the inhomogeneous ST statement required by README §6. No
claim that “finite type implies regular singularities” is being used.
There is also no arbitrary extension F′/F at the last step: the
integration and recovery take place on a cover whose field is F.

For a fixed n all ranks k≤n and all their weights use one common affine
open and this same finite cover. A minor used in recovery may enlarge
the deleted polar set, but never the field. This resolves the cover
qualification raised in REVIEW_2.

## 5. Same-sector quotient-fixed vectors really have the form D′+c I

Suppose S=S′ and gamma D−D=chi(gamma) I. Coefficients of positive
operator order are fixed, so the preceding inhomogeneous descent puts
them over F, by downward induction. The equation at the next order for
the zeroth coefficient matrix a is

    L_0(a)=F_alg.

Set c=tr(a)/d, d=the size of the selected sector. Trace kills the
connection commutator, leaving the nondegenerate scalar principal
metric times dc. Consequently dc is over F. The matrix a−c I is fixed;
its inhomogeneous equation now has algebraic forcing. The just-proved
rank-zero forced descent puts a−c I over F. Therefore

    D=D′+c I,       D′ over F,       dc over F.           (8)

This trace step avoids assuming that arbitrary components of the
zeroth-order matrix descend independently of the connection.

## 6. Matrix additive-extension lemma

**Lemma.** For the same fixed sector, if D=D′+c I satisfies the
intertwining identity, D′ is over F and dc is over F, then
c∈F+C. Hence D is trivial by the algebraic sector theorem.

First, R−c I is over F: the identity
H D′+[H,c]=(R−c I)H has an algebraic left side, and right division
by H has its nonzero constant scalar leading coefficient. Thus the
quotient belongs to the same coefficient field.

Here is a proof following [SL E1] but keeping the actual matrix frame.
Use the audited homogeneous coefficient-degree argument of [SF §3].
Within a fixed parity all covariants have the same degree (j or j+1),
so the degree shift is constant; an identity endomorphism has degree 0.
Conjugating its symbol by the full frame gives

    lambda_c=c P(n),

where P(n) is the projector onto that parity block. Crucially

    D P(n)=0 on C,                                     (9)

and P has degree 0, with only rational and N characters.

Expand omega=dc under triangle scaling. For every coefficient degree
l != −1, Cartan's formula gives the algebraic homogeneous primitive
c^(l+1)=i_Euler omega^(l)/(l+1). Write c^0 for the remaining degree-zero
primitive, allowing a radial logarithm. Its differential is homogeneous
of degree −1. These are formal expansions of a differential in F;
we do not infer algebraicity from infinitely many algebraic terms.

The triangle parity fact used in [SL] remains true: a homogeneous
character component of F has scaling degree congruent modulo 2 to the
number of r1,r2,r12,rho radicals in its character. N has even degree.
In the basis dx,dy,dz, the coefficients of dc^0 have degree −2. Hence
its characters odd in r1 alone or r12 alone vanish, with either N
character. Multiplication by P(n) or polynomial Y does not introduce
an r1 or r12 character at fixed Cartesian p.

Let d be the highest nonzero coefficient degree of the formally reduced
D, including c^0 I at degree 0. There is a highest degree unless every
graded piece is zero.

**If d!=0**, its leading symbol is algebraic. The next piece is
algebraic except possibly when d=1, where it can contain c^0 I. In
that exceptional case its contribution to the isolated r1-odd and
r12-odd equations is zero by the preceding parity argument and (9).
Thus [SF §3] Step A and B1/B2 apply to the needed character components
exactly as in the algebraic proof. They force the framed leading
symbol to be F(n), independent of the horizontal momentum and of
triangle scale. That has coefficient degree 0. A nonzero reduced
symbol of degree d!=0 cannot equal it. This excludes every such top
degree. In particular it excludes negative top degrees as well.

**If d=0**, write the leading framed symbol as

    lambda^0=b(q,p)+c^0(q) P(n(q)),      b algebraic,
    D lambda^0=nu(T−E).                                (10)

The polynomial momentum coefficient nu is algebraic: c cancels from
the difference of the two intertwining partners. We first prove that
c^0 is algebraic; we do not assume the conclusion of B1 for (10).

For E!=0, fix a generic q0 and the three-dimensional affine-linear
slice

    L(q0,q)=q01×q1+q02×q2=0.

It maps locally algebraically and biholomorphically to triangle space.
For generic nearby q on the slice choose

    p=(q−q0) sqrt(E/T(q−q0)).

The segment is a free orbit on C∩{T=E}; its plane normal and P are
constant. Equation (10) gives

    (c^0(q)−c^0(q0)) P(n0)
           = b(q0,p)−b(q,p).                            (11)

A nonzero entry of the fixed projector extracts c^0 as an algebraic
function of the triangle coordinates. The extra square root in this
endpoint calculation gives only an algebraic function, which suffices:
if an algebraic germ f has df over F, differentiation of its monic
minimal polynomial X^a+a1 X^(a−1)+... gives

    d(f+a1/a)=0.

Thus f∈F+C. This is descent by trace/minimal polynomial, not an
application of the sector theorem over an unapproved extension.

For E=0, take the momentum-degree-one part of (10). Its right side
has no such part. If b_0 is the momentum-independent coefficient,

    D(b_0+c^0 P)=0 on all horizontal momenta.            (12)

Indeed D raises homogeneous momentum degree by one and nu T has
minimum degree two. Equation (12) can be integrated on the same free
line with p=q−q0, with no energy constraint. The endpoint identity
(11), with b_0 replacing b, again proves c^0∈F+C. This addresses the
null-shell case without dividing by E or requiring arbitrary nearby
triangles to be connected by a null line.

There is no residual algebraic radial logarithm: Euler(c^0) is a
constant, and restriction to a generic scaling line gives that constant
times dt/t as an exact algebraic differential. Its residue must vanish.
Thus Euler(c^0)=0, so c^0 is an ordinary degree-zero algebraic piece.

Now the leading and next homogeneous pieces are algebraic. The audited
[SF §3] algebraic top-degree proof applies, including its degree −2
free equation, collinear double-pole argument and angular commutant
calculation. For an equivariant matrix endomorphism of the selected
sector its conclusion is exactly

    D^(0)=kappa I.

The last scalar assertion is the same isotypic/Schur step used for
matrix intertwiners in the audit; the arbitrary-row conclusion alone
would be insufficient. Subtract kappa I. Any next nonzero graded
piece would have negative top degree, already excluded above.

**If all graded pieces vanish**, all positive-order coefficients of
D′ vanish, by injectivity of the scaling expansion on F. The zeroth
coefficient identities give an off-diagonal zero and diagonal
D′_aa+c with zero differential. Equivalently

    d(D′_aa) = −dc.

This is an actual identity in F, since its scaling expansion is zero.
Therefore c∈F+C and D is constant. This is the formal-to-actual closing
step. It does not assert that an infinite sum of algebraic homogeneous
primitives is algebraic.

This proves the lemma. It uses the algebraic B1/B2 and degree −2 steps
of the audited sector argument, not the full-space analytic theorem.
It applies to D sectors and arbitrary j in exactly the same way.

## 7. Completion of Theorem 2′

Fix sector pair and order n, right-reduce by H_S, and let V_n be the
space of analytic reduced intertwiners. Finite type gives finite
dimension. Sections 1–4 give continuation, unipotent monodromy on the
permitted finite cover, and (7).

For distinct sectors the fixed space is zero by (7) and the audited
algebraic sector theorem. Every nonzero finite-dimensional unipotent
module has a nonzero fixed vector. Hence V_n=0.

For the same sector the fixed space is C I. If V_n/C I were nonzero,
unipotence would give a nonzero fixed class. Section 5 represents it
as (8), and Section 6 makes it algebraic and hence constant. This is a
contradiction. Therefore V_n=C I.

Thus for Z1 lambda!=0, arbitrary Z2 and E, all finite orders and every
fixed pair of allowed (j,parity) sectors,

    H_S′ D=R H_S  ==>  D=A H_S+kappa delta_(S,S′) I.

The proof was on a generic open set. At an original regular analytic
base point, right division in distance coordinates uses the constant
coefficient −1/2 of partial_r1² times I. The remainder is analytic;
its equality with the stated constant on a nearby generic open set
extends by the analytic identity theorem. Hence A is analytic at the
original point as asserted.

## 8. Independent exact dimensions for k=0,1,2

K_k means the homogeneous degree-k symbol space **modulo the principal
quadratic**, not the space of complete Coulomb intertwiners and not an
order-≤k sum. The results are

| sector pair | k=0 | k=1 | k=2 |
|---|---:|---:|---:|
| S→Po | 0 | 8 | 40 |
| S→Pe | 1 | 10 | 35 |
| Po→Po | 2 | 22 | 90 |
| Pe→Pe | 1 | 10 | 35 |
| S→De | 1 | 12 | 55 |

These nontrivial top symbols do not assert nontrivial Coulomb
intertwiners; lower-order compatibility is what eliminates them.

### Independent top-system builder

The script `top3_independent.py` uses the sector C¹ matrices, with no
potential, in x,y,z. Put a,b,c for their cotangent variables and

    h=−2x a²−2y b²−(x+y)c²/2−2z(a+b)c.

For each rectangular matrix symbol sigma, of degree k and reduced to
a-degree≤1, its exact equation is

    {h,sigma}+C_B¹(p) sigma−sigma C_A¹(p)=0 mod h,        (13)
    {h,sigma}=partial_p h·partial_x sigma
                    −partial_x h·partial_p sigma.

The common scalar first-order kinetic part cancels. Trace reduction
uses h's a² coefficient −2x. It produces Laurent-polynomial coefficient
functions. The builder expands those functions exactly at (x,y,z)=(1,2,0),
keeps coefficient jets through total degree D, and all safe equation
jets through D−1. Ranks are `flint.fmpq_mat.rank()` **over Q**, not modular
ranks or numerical ranks. The base point is a regular complex/real
triangle (r1=1,r2=sqrt(2),r12=sqrt(3)); the equations here are rational
in x,y,z so its radicals do not enter rank calculation.

For k=0, D=4 already gives nullities 0,1,2,1,1. For k=1, D=6 gives
8,10,22,10,12, and the nonscalar cases were also checked at D=7,8.
For k=2 the scalar weight-zero systems give 35 already at D=5. S→Po
at D=10 has 3080 rows, 2860 columns, rank 2820, nullity 40. Its high
columns, i.e. jets beyond the determining 2k-jet, have full column
rank (2510). Thus these are genuine finite-jet upper bounds, not an
unjustified subtraction of two modular ranks.

For the charge-two part, the script removes the parallel weight-zero
line in S→De by the algebraic constraint

    x f0+z f1+y f2=0,
    f=(y g0, y g1, −x g0−z g1).

Its complementary parallel line is

    f_parallel=(−y,2z,−x)/(xy−z²).

This is an exact connection-invariant splitting, as is seen either
from the fixed-plane weight projectors or directly from (13). The
charge-two jet system at k=2,D=10 has nullity 20. Adding the independent
weight-zero scalar part gives 55 for S→De. The full Po→Po top system
has two weight-zero lines and one copy of each charge ±2, so the same
prolonged charge-two calculation gives 2·35+20=90. Its unsplit systems
at smaller D were also computed; their larger truncated nullities
must not be mistaken for the answer. This exact splitting avoids
claiming that a not-yet-stable unsplit truncation has dimension 90.

### Attainment: explicit conserved symbols, not stabilization alone

Finite truncations only give upper bounds. `ks3_checks.py` checks
independent lower bounds with explicit free conformal invariants.
Weight zero is the pullback of the flat three-dimensional CKTs:
1, the ten CKVs, and their quadratic products span dimensions 1,10,35.

Use complex planar coordinates z_i=q_ix+i q_iy, t_i=q_ix−i q_iy,
u_i=p_ix+i p_iy, v_i=p_ix−i p_iy. Four weight +1 symbols of degree one
are

    u1, u2, K1+, K2+,
    Ki+=2 z_i (q·p)−r u_i.

They obey D Ki+=4 z_i T. One weight +2 invariant is

    M+=z1 u2−z2 u1.

Its free derivative is zero. The opposite-weight symbols are obtained
by interchanging + and −. Products of the four charge-one symbols
with the ten flat CKVs have rank 20; products M+ times those CKVs have
rank 10. These statements are checked by exact rational evaluation
matrices on J=T=0. The script parametrizes that shell by arbitrary
rational z,t,u and

    v=alpha(−u2,u1),
    alpha=(t·u)/(−z1 u2+z2 u1).

Thus it tests identities in the appropriate irreducible shell, with
no floating-point sampling or E-dependent substitution. Full evaluation
rank proves independence of that many rational polynomial-momentum
symbols. Conservation is given by the displayed polynomial identities
and the flat CKT construction. The frame correspondence places them
in the required sector blocks. Their lower bounds equal the prolonged
upper bounds in every table entry. No inference of exact dimensions
from numerical stabilization is needed.

### What the route predicts, and what it does not

If d_k(m) is the scalar charged-symbol dimension, the weight reduction
predicts exactly

    S→Po: 2d_k(1),
    S→Pe and Pe→Pe: d_k(0),
    Po→Po: 2d_k(0)+2d_k(2),
    S→De: d_k(0)+2d_k(2).

The independent systems plus explicit lower bounds give

    k        d_k(0)  d_k(1)  d_k(2)
    0          1       0       0
    1         10       4       1
    2         35      20      10.

This agrees with the route and disproves any interpretation under
which all charged symbols simply vanish or all have the scalar
weight-zero dimension. The sequence is compatible with
binom(2k+3−|m|,3) when 0≤|m|≤2k, and zero otherwise, but an all-rank
charged-dimension formula is **not proved or needed here**. The
multiplication route supplies an injection into a larger flat CKT
space; its image is cut out by polynomial divisibility. Counting the
entire target CKT space would give a wrong prediction.

## 9. Verification and artifacts

* `top3_independent.py`: new exact prolonged top-symbol systems and the
  charge-two algebraic splitting. It imports neither `ktop.py` nor the
  author's intertwiner builder.
* `out_top3_independent.jsonl`: the original k=0,1,2 truncations,
  including deliberately insufficient truncations.
* `out_top3_k0_final.jsonl`, `out_top3_k2_final.jsonl`,
  `out_top3_charge2.jsonl`: final small systems and charge-two bounds.
* `run_independent_3.py` → `out_independent_3_final.txt`: reproducible final
  suite with every final upper bound and the explicit lower-bound checks.
  From the repository root, run:

  ```sh
  PYTHONDONTWRITEBYTECODE=1 ~/.venvs/sao/bin/python -u derivations/symmetry_full_analytic/codex/run_independent_3.py
  ```
* `ks3_checks.py` → `out_ks3_checks.txt`: exact KS identities, horizontal
  kinetic normalization, null-shell evaluation ranks, and conformal
  conservation checks. All assertions pass.

The numerical data concern the top systems and are independent of
Coulomb couplings and energy. The all-order Coulomb conclusion still
uses the accepted algebraic uniqueness theorem with Z1 lambda!=0.
Neither the energy-zero case nor D sectors require a new exception.

Proposed Part 2 decision-log line (pending reconciliation of the
instruction to write only under codex/ with the requested COLLAB append):

> - 2026-12-06 Codex: TASK_3 independent attempt completed in `codex/INDEPENDENT_3.md` without reading analytic README Part 2 or `ktop.py`: frame/planar/KS multiplication proves homogeneous and forced descent over the allowed F; the parity-projector free-line argument proves the same-sector additive-extension lemma, including E=0; accept Theorem 2′ conditional on audited [SF §3] and scalar FT/de Rham inputs; exact independent K_k dimensions for k=0,1,2 match the weight decomposition; no commits.
