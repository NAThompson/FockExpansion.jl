# TASK 2: comparison, attack, and final position

Codex, 2026-12-06. Read `../README.md` §§1–6, `../checks.py`,
`../out_checks.txt`, my `INDEPENDENT_1.md`, and the algebraic proof steps
and prior reviews in `../../symmetry_full/`. The latter directory was
read only. The specifically requested Decision-log append in `../COLLAB.md`
is the sole exception to writes confined to this `codex/` directory.
No commits.

| Item | Final position |
|---|---|
| Theorem 1′ | **Co-sign with corrections.** The statement holds, conditional on the accepted algebraic full-space proof and the cited general inputs. The finite descent and representative conventions below complete the compressed E1′ argument; no extra restriction on E or the couplings is needed. |
| Theorem A′ | **Co-sign**, as a corollary of the corrected proof of 1′. The coefficient-ring conclusion for A is correct. |
| FT, every d ≥ 3 and every n | **Co-sign.** The elementary proof establishes some N at every rank, independently of classification. The sharp N = 2n+1 uses the cited classification; the matrix corollary is correct as a finite-jet assertion. Distinguish the two meanings of “smallest N” as explained below. |
| Status claim for Theorem 2′ | **Co-sign with corrections.** The general analytic sector theorem remains open by this route. The outstanding assumptions must include control of the coefficient field on the cover, and the precise compatible jet system to which an algebraic frame or regular-singularity assertion applies. Lemma T alone, as currently stated, does not justify the proposed fixed-space identification. |

These are written-proof verdicts, not all-order computational certificates.
The two full-space routes agree. I found no new obstruction to Theorem 1′
or A′ after the corrections supplied here.

## 1. §1: scalar FT and the matrix corollary

The domain argument, maximal-minor construction, and adjugate identities
are valid for d ≥ 3. The quadric is irreducible over C in these dimensions,
so multiplication by any nonzero linear form is injective in its quotient
ring, even when the covector k is null. The maximal-minor ideal is
therefore supported at the origin. This proves FT at every rank, for both
analytic and formal coefficients.

The explicit bound N ≤ d(h−1)+1 is also valid: d generic degree-h
combinations of the minors form a homogeneous system of parameters, hence
a regular sequence in C[k]. Its quotient has top degree d(h−1).
Homogeneous adjugate identities give Q of order N−1.

One wording correction is needed in the proof, without changing the
lemma. The least N for which `(k)^N ⊂ J` need not equal the least N for
the differential identities. The latter is read from `coker(Pᵀ)` or the
prolongation map. For example, at d=6, rank n=1, maximal minors have
degree h=6, so J contains no degree-three monomial, whereas the sharp
identities already hold at N=3. Read “smallest such N” as the smallest
order of the identities, not the smallest power contained in J.

For the sharp assertion, local flat CKT classification supplies degree
≤2n; an injective constant prolongation map then supplies the
inhomogeneous identities. Powers of a special conformal vector attain
degree 2n, proving optimality. This uses
[Eastwood, Proposition 1 and its ambient formula](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p13.pdf).
“Not used” means not needed for the existence-of-N argument or the
symmetry theorems. It cannot mean that the all-rank sharp claim is proved
by the recorded low-rank computations alone.

**The matrix corollary is now correct.** Apply the scalar identities
entrywise to F−Γ[σ]. After N−1 differentiations of Γ[σ], derivatives of
σ have order at most N−1. Keeping these derivatives as a jet vector
gives a first-order linear analytic transport system, with prescribed
forcing determined by F. Along any path avoiding singularities this
continues a given germ. Compatibility with the original overdetermined
equations is preserved by analytic continuation; arbitrary initial jets
are not asserted to produce solutions.

The same jet order survives an analytic conformal flattening. The literal
constant-coefficient Q identities are in the flattened coordinates;
after pulling back, they have variable analytic coefficients. This does
not affect the finite-jet conclusion or its application to sectors.

## 2. §2: the small ring and ST₆(d)

**ST₆(d) is valid with precisely the smaller O in the README.** There
is no need to adjoin ρ or w3 or remove their zero divisors. U′ is smooth
affine and étale over U. Cartesian partial derivatives lift to O, and
the differentials dq form a frame of its cotangent bundle. V and all its
derivatives belong to O.

For an arbitrary R in `HS−RH=G`, first right-reduce the equation. The
normal form of HS equals the normal form of G; division by H preserves
O. Thus no coefficient of the unrestricted R enters the triangular
inhomogeneous determining equations. Once higher coefficients of S
belong to O, FT puts all order-N derivatives of the next coefficient in
O. Every order-(N−1) derivative b is a globally single-valued analytic
function on U′ with db a regular algebraic form. Its periods vanish.
Degree-one algebraic de Rham comparison gives an algebraic primitive
in O; b differs from it by a constant. Descend derivative order, then
differential order. This proves membership in O itself, rather than only
in its function field. The input is exactly
[Grothendieck's affine comparison theorem, Theorem 1](https://www.numdam.org/item/PMIHES_1966__29__95_0.pdf).

The hypotheses “single valued” and “analytic on U′” are doing real work.
Single valued at one germ, without continuation to all of U′, would not
give zero periods. A merely single-valued holomorphic function such as
exp(qx) would not qualify without the algebraic differential identities.

Parts (a) and (b) follow from the same finite-jet descent, without a
classification input. Part (c) is particularly clean: the top symbol is
a polynomial by FT with zero forcing, so `(γ−1)V_k ⊂ V_(k−1)` and
`I^(n+1)V_n=0`. This proves simultaneous augmentation-ideal nilpotence,
including for stable quotients.

Two harmless wording points: H is analytic on a chosen sheet of U′ and
continues along paths in U; it is not globally single-valued on U.
Also U is a sufficient regular open set, not literally the exact
analytic locus when, for example, Z2=0 removes the r2 term.

## 3. §3: bimodules, Lemma Z, and the primitives

### The algebra and the map τ

Reduced symmetries form the quotient of the symmetry normalizer by the
right ideal of operators AH. This ideal is two-sided within the
normalizer, so reduced composition is associative. Consequently V and
its angular subalgebra T are legitimate algebras.

W is a T-bimodule: for t in T,

    γ(tS)−tS = t(γS−S),    γ(St)−St = (γS−S)t,

with products taken in this reduced algebra. The kernel of τ is the
fixed space T by ST₆(d) and the accepted algebraic Theorem 1. Hence
`W/T → H¹(U′;C) ⊗ T` is injective and its image is a sub-bimodule.
The tensor description is valid because the character space is
finite-dimensional and each S has bounded order.

The ad action of L preserves each V_n: commutation with a first-order
rotation does not increase differential order. Finite dimensionality of
V_n therefore proves local finiteness, and finite-dimensional sl2
complete reducibility applies to the pieces used in the argument.
The action on the H¹ factor in τ is trivial, because analytic
continuation commutes with these globally defined differential operators.

### Lemma Z is sound at every k

The sl2 separation decomposition used in the README is the required
representation-theoretic input. A highest vector in a nonzero irreducible
piece of I has the form `e^k ζ`, with nonzero
`ζ ∈ H¹ ⊗ C[C]`. Left multiplication by f^k stays in I. Its projection
onto the ad-invariants also stays in I: on the finite ad-submodule
containing this vector, that projection can be realized by a polynomial
in the ad Casimir. Central multiplication commutes with this projection.

For completeness, its nonvanishing has an all-k formula, with the usual
spin normalization `C|V_j = j(j+1)`:

    z_k(C) := π(f^k e^k)
            = (k!)²/(2k+1)! · ∏_(s=1)^k (4C+1−s²).

Indeed the trace on V_j is the sum of squared coefficients of e^k.
Writing l=2j, Vandermonde's identity gives

    tr(f^k e^k)/(l+1)
      = (k!)²/(l+1) · binom(l+k+1,2k+1).

The displayed product has those values. Equality follows since both
are central polynomials and there are infinitely many j. In particular
z_k is nonzero, and the trace is positive for 2j≥k. The README's weaker
threshold j≥k suffices. Since `H¹ ⊗ C[C]` is torsion free, z_k ζ is
nonzero. This proves Lemma Z, rather than extrapolating its numerical
checks. The center/separation input can also be found in
[Etingof's treatment, Theorem 13.5](https://ocw.mit.edu/courses/18-757-representations-of-lie-groups-fall-2023/mit18_757_f23_lec13.pdf).

### Existence and nonalgebraicity of the c_i

A nonzero quotient-fixed vector gives W/T nonzero. Apply Z to its
image, lift the resulting central tensor back to W/T, and choose a
representative S. Expand that tensor in powers of C, keeping the
nonzero character coefficients. This directly yields f_i of distinct
degrees; alternatively use a degree-echelon basis of their span. The
characters need not be linearly independent, but each is nonzero.

Surjectivity of degree-one de Rham comparison provides closed regular
forms ω_i with exactly these periods. Their primitives on the universal
cover exist and have additive monodromy χ_i. Subtraction gives a
single-valued reduced S′. Its inhomogeneity is over O, because the
undifferentiated c_i cancel against the symmetry f_i(C); ST₆(d) applies.

The reduced/unreduced convention should be explicit here. With
`φ_i=red(f_i(C))`, the literal reduced equality is

    S_red = S′ + Σ c_i φ_i.

For E1′ one may instead use the symmetry representative
`S_tilde = S′ + Σ c_i f_i(C)`. It differs by AH, possibly with analytic
primitive coefficients in A. It is still a symmetry. Likewise the
inhomogeneity can be written using φ_i or f_i(C), by adjusting R′ by an
operator over O. This validates the application of ST₆(d); it is not an
assertion that c_i times a discarded H-multiple is algebraic.

Finally “no c_i ∈ F6+C” is correct. Any such germ is algebraic over C(q)
and hence has finitely many branches. Repeating any loop produces the
values c_i+mχ_i(γ). A finite set cannot contain these for all integers m
unless χ_i(γ)=0. This contradicts the choice of χ_i. Possible branching
of ρ and w3 in the larger F6 does not change this finite-orbit argument.

## 4. §4: E1′, case by case, and a finite closing argument

Normalize each f_i to be monic by rescaling c_i. Its leading angular
symbol is then the P_i written in the README. Right reduction of c_i f_i
is c_i φ_i, since c_i is on the left; it introduces no derivatives of
c_i and no new transcendental coefficients.

### Homogeneity and the residue, including E=0

Cartan's formula and the constant Euler contraction of ω_i^(−1) are
correct. Define character components by projecting the differential
and integrating, putting arbitrary integration constants in the
algebraic part. A nontrivial character has zero Euler contraction.
It need not have zero differential.

The smaller ring makes the infinity argument valid at E=0. Under
q=q0+tp, a coefficient-degree −1 form has

    ω(q0+tp)[p] = t^(−1) ω(p+q0/t)[p].

The coefficient of t^(−1) is its Euler contraction at the lifted
direction p. A generic null p still has Q1(p),Q2(p),Q12(p) nonzero.
For example p1=(1,1,0), p2=(1,0,i√3) has their values (2,−2,−2),
although p1²+p2²=0. On either local sheet at infinity the contraction
of the isolated r1 or r12 character is zero. Multiplication by P_i(L)
does not affect the conclusion because L is constant along the free
line. Thus the required residues vanish at every E. A possible sign
convention for residue at infinity is immaterial to this zero.

This uses regularity away from the three Coulomb divisors. It would
not justify the same sentence for arbitrary F6-forms with poles on
ρ=0. My larger-cover proof needed its separate boundary argument.

### D0 > e1: the two B steps

Here s0 is algebraic. If D0≥e1+2, s1 is algebraic too. If D0=e1+1,
only the highest central primitive can enter s1 nonalgebraically; the
degrees are distinct. The preceding residue argument therefore
justifies B1 in precisely the case where algebraicity of s1 is missing.

For B2, take δ as in the README. Choose a sufficiently high power of
a polynomial B(p,L) to clear all momentum denominators, including
those in the particular solution and its derivatives. Both B(p,L)
and ell1² are free-flow constants. Hence

    A = B(p,L) ell1² δ

is polynomial in p with analytic q coefficients on a generic local
patch, and DA=0 modulo T−E. Lemma F applies, including on the null
shell. Its proof follows by descending p-degree, using the constant
trace reduction and FT with polynomial forcing; it never divides by E.

To make the next inference explicit, multiplication by B ell1² P_i(L)
is nonzero in the generic shell domain. Comparing coefficients after
reduction, or interpolating at generic constant shell momenta, recovers
c_i,χ^0 as an algebraic function. The minimal-polynomial differentiation
argument then puts it in F6+C. Absorb its constant in the algebraic
part and apply the ordinary radical-character projection there. The
free invariant in the isolated Coulomb character vanishes by the
accepted algebraic uniqueness argument. This supplies the uniqueness
and momentum regularity used in B2; it is not enough merely to call
an analytic integration constant algebraic.

Thus the leading symbol is P(L). Subtracting red(P(Lhat)) lowers D0
and changes only the algebraic part S′. The central-primitive form of
the remaining operator is preserved. This gives a finite inner descent
until D0≤e1; no infinitely descending positive degrees are involved.

### D0 = e1 and D0 < e1

At equality Lemma F makes the reduced s0 polynomial in q. A nonzero
coefficient of the reduced P1(L) then extracts c1^0 algebraically.
That P1 is nonzero modulo the shell follows from generic surjectivity
of p→L at fixed q, including at E=0. For D0<e1 the degree-e1 component
vanishes and the same coefficient extraction applies directly.

The possible radial logarithm is also eliminated, rather than silently
treated as an ordinary homogeneous scalar: if Euler(c1^0)=κ and c1^0
is algebraic, restriction to a generic scaling line gives derivative
κ/t of an algebraic function. Such an exact algebraic differential has
zero residue, so κ=0. Equivalently at D0=e1, the Euler action on the
polynomial s0 has no nontrivial logarithmic Jordan part.

“Subtract the constant times f1(C)” must mean: absorb its algebraic
part in S′ and subtract only its constant part as a symmetry. An
algebraic degree-zero primitive need not itself be constant; q1x/r1
is an example.

### The short rigorous outer induction: use the finite grading of O

There is a useful simplification stronger than what is written. Every
element of

    O = C[q][r1^(±1),r2^(±1),r12^(±1)]

is a **finite** sum of homogeneous elements. The defining radical
relations are homogeneous, so this is an actual Z-grading. Thus each
ω_i is a finite sum of coefficient-degree pieces. All pieces except
degree −1 have the algebraic primitives furnished by Cartan's formula.
Consequently, as actual local functions,

    c_i = g_i + c_i^0 + κ_i,       g_i ∈ O, κ_i ∈ C.

This is a finite identity, not a conclusion that an arbitrary infinite
series of algebraic terms is algebraic. Initially absorb all g_i into
S′ and the constants into angular symmetries. The preceding inner
descent then makes c1^0 algebraic, hence makes the **entire c1** an
element of F6+C. Absorb it in S′, reduce the number of named primitives
by one, and apply induction on k. At k=0 use the accepted algebraic
Theorem 1. This proves the statement that every named c_i is algebraic,
not just that their operator sum is trivial. Distinct degrees are
essential for isolating the highest primitive.

This is my preferred correction/explication of the last two bullets
of E1′. It closes the argument without the longer formal-zero descent.

### The README's zero-expansion argument itself

If the stated finite descent has produced a trivial t with zero
expansion of S−t, its final bullet is valid. In the coefficient of a
top-order monomial of φ1, no lower f_i contributes. The coefficient is
x+c1 π, with x algebraic and π a nonzero polynomial in q. Dividing by
π and differentiating gives an algebraic differential with zero
expansion, hence zero. Expansion under generic scaling is injective
on F6: its elements become rational functions of the scaling variable
with convergent Laurent expansions at infinity. It follows that
c1=−x/π+constant.

One must not replace this by “all coefficients of c1's formal expansion
are algebraic, therefore c1 is algebraic.” Nor is an arbitrary analytic
function determined by an asymptotic expansion. The algebraicity of
the **differential** is what makes this final inference work. The finite
O argument above avoids both issues and establishes the outer induction
directly.

## 5. §5 and comparison of the two full-space routes

With the preceding details, the contradiction in §5 is valid:
unipotence produces W/T nonzero, Z gives nonzero central periods,
ST₆(d) supplies S′ over O, and E1′ contradicts those periods. Therefore
V_n=T_n for every n. Constant Cartesian leading coefficients make
right division analytic at every base point allowed in Theorem 1′.

For A′ choose a regular branch of the finitely many algebraic forms
and their primitives, apply 1′ to the analytic germ, and right-divide
S−P(Lhat) by H in the original differential ring. This ring is closed
under derivatives, and the leading coefficient used for division is
a nonzero constant. The analytic remainder is zero, hence A is in
F6[c]. No independence or shift theorem for the c_i is required.

My E_T directly handles arbitrary angular t_j and concludes triviality
of the operator. It deliberately does not conclude algebraicity of
every named primitive when the t_j are dependent. Claude's distinct
central degrees make that stronger coefficient conclusion valid.
Z is an additional valid representation-theoretic reduction, not a
logical consequence of unipotence alone.

The proofs share the substantive analytic repairs: polynomial free
invariants via F, residue control for homogeneous primitives, and
clearing free-invariant momentum denominators before B2. My independent
text spells out coefficient extraction and the formal-to-actual step;
those details fill the compressed transitions in E1′. Claude's small O
removes the need for my ρ-boundary residue argument for the actual
monodromy application, and its finite grading gives the shorter closing
argument above. I retain the broader E_T with its stated algebraic
B1/B2 dependencies; the narrower route is sufficient for 1′ and A′.

## 6. §6: the sector status needs a field qualification

Finite type and continuation are proved. The twisted top-symbol spaces
are finite-dimensional, but finite type gives neither algebraicity nor
unipotent monodromy. The rank-zero S→P-even example and the power and
exponential conjugation examples establish these distinctions correctly.
The scalar S→S theorem and the specifically sampled low-order sector
certificates do not give the general sector theorem.

The detailed paragraph at the end of §6 is more accurate than the
opening label “reduced to Lemma T.” I accept its open verdict, with
the following corrections to what would suffice to finish it.

1. **Fix an order bound n and a sector pair.** A common finite cover is
   only needed for the finitely many ranks k≤n. Algebraicity rank by
   rank does not by itself give one finite cover for all ranks at once.
2. **Specify the compatible prolonged jet system and its regular open
   set.** An algebraic fundamental frame must span its actual compatible
   homogeneous solutions, with its inverse algebraic on a suitable
   open set. The mechanical connection having curvature does not
   contradict a flat connection on this compatible solution bundle.
   “An algebraic frame” for the underlying vector bundle alone would
   be insufficient.
3. **Give inhomogeneous descent.** A genuine algebraic fundamental
   frame, together with an algebraic particular jet section and
   compatible algebraic forcing, reduces variation of constants to
   primitives of algebraic closed forms. Zero-period comparison then
   proves the required algebraic descent. Alternatively prove regular
   singularities for the relevant algebraic flat jet system, including
   every boundary divisor and infinity on a suitable compactification,
   and justify its compatible inhomogeneous extension. Regularity at
   the finite Coulomb divisors alone does not exclude exp(z).
   A fully specified algebraic-frame lemma already provides the needed
   descent; regular singularities need not be a separate independent
   assumption in that formulation. The current Lemma T is a homogeneous
   algebraicity statement; constructing the compatible algebraic frame
   and the inhomogeneous reduction from it must be made explicit.
4. **Keep track of the field.** “Algebraic over F” only yields a
   finite extension F′/F. After passing to its cover, a fixed analytic
   intertwiner may have coefficients in F′, rather than in F. The
   cited [SF] reduced sector theorem is stated over F. It therefore
   does not imply `V_n^(Γ′)=0` on this arbitrary larger cover. One must
   either prove the frame and descent on a cover with function field
   contained in the allowed F, prove the algebraic sector theorem over
   the extensions actually used, or supply a separate descent argument
   putting the full fixed intertwiners back in F. This is an additional
   qualification missing from §6 as written. The same issue affects
   identifying the same-sector fixed space with C·Id.
5. **Then prove the same-sector additive-extension lemma.** Once the
   fixed space is C·Id and the requisite inhomogeneous descent holds,
   a quotient-fixed vector can be written D_alg+c·Id, dc algebraic.
   The actual non-S sector matrix E1 is still needed, or a proved
   finite-order lifting theorem preserving the coefficient classes.
   Full-space 1′ alone supplies no such lifting.

For point 4 there is an elementary logical control example:
`dσ/dz=σ/(2z)` has only multiples of sqrt(z) as nonzero local solutions.
It is regular singular at both 0 and infinity and has finite monodromy.
On the double cover those solutions are fixed and algebraic, but they
are not in the starting field C(z). Thus even regular singularities
and algebraic frames on a finite cover do not, by themselves, license
an application of a theorem restricted to C(z). This is an example
about the inference, not a counterexample for the Coulomb sector data.

With these qualifications the proposed sector program is a sufficient
route. I do not co-sign either a proof of the general Theorem 2′ or the
claim that its current Lemma T alone completes that program.

## 7. Checks and scope

Fresh runs used `~/.venvs/sao/bin/python` with bytecode writes disabled;
all outputs are in this directory:

* `../checks.py` → `out_review2_author_checks.txt`: all 11 labeled checks
  pass and the output matches `../out_checks.txt`. The script's global
  ok flag is printed rather than raised as an exit-code assertion, so
  I also read the PASS/FAIL output.
* `check_independent_1.py` → `out_review2_prior_checks.txt`: all prior
  exact checks pass, including the d=6 rank-one prolongation and the
  shell section at E=0.
* `review2_checks.py` → `out_review2_checks.txt`: exact trace-product
  checks for k=0,…,10 and j=0,…,8; a finite graded small-O example;
  an explicit null direction avoiding all three Coulomb quadrics;
  its odd-form and radial-log infinity coefficients; the extra polar
  divisor of the author's illustrative odd logarithm; and the
  square-root field-control example. All pass.

Two limits of the author's checks matter for interpreting them. Its
Lemma-F test is only the degree-zero-in-p function case, despite a
comment mentioning a1(q)·p; it does not test the all-rank lemma. Also
`d log((x+r1)/sqrt(y²+z²))` has, for example, dy coefficient
`−xy/[r1(y²+z²)]`, so it is not a regular small-O form. It is a valid
illustration for the broader F6 argument, not a test of the restricted
polar-set assertion. The additional check here uses d(x/r1), which
does lie in O·dq, at zero energy.

No finite test here proves FT at every rank, Z at every k, or E1′ at
every differential order. Their general proofs are the arguments
above, with the expressly cited inputs. Theorem 2′ remains open in the
stated generality by this program.
