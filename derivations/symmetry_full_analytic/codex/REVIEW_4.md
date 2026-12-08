# TASK 4 — audit of the written Part 2

Codex, 2026-12-06. Target: the frozen `../README.md`, lines 156–312,
especially §§6–8. Line numbers below refer to that version. I checked the
referenced [SL] conventions and E1, [SF] §3 and the sector formulas, my
`INDEPENDENT_3.md`, and the displayed computational artifacts. I did not
edit the README or anything in `audit_thm2p/`. No commits.

**Final position: co-sign with corrections.** I continue to accept the
theorem conditional on the algebraic sector theorem and scalar FT/de Rham
inputs. I do **not** co-sign the assertion that the present text is already
complete as written. There are false literal statements about the cover,
complex KS locus and coefficient ring, and missing lines in the frame and
forced-descent arguments. These are repairable within the proposed route;
my independent proof is not a substitute for repairing them in this text.

## 1. Setting, frames and (6.1)

### 1.1 Cover and field — correction required

Exact sentence, L160–161:

> “with U, U′, Γ′ and 𝒪 = ℂ[U′] exactly as in [SL §1]: U′ is smooth affine with function field 𝔽”

[SL §1] actually says **function field contained in** 𝔽. Its indicated
cover makes `r=|w|, r1, r2, r12` single valued. The minimal such cover has field
`K=C(w,r,r1,r2,r12)=C(r1,r2,r12,w3)`, whereas
`𝔽=K(ρ)`, `ρ²=r`. It has not explicitly specified that last double cover.
The [SL] subset formulation permits the larger choice, so this is an
underspecified identification, not a proof that no suitable cover exists. This is
not a new forbidden field extension: either retain `K⊂𝔽` throughout or
explicitly adjoin ρ. The latter cover is still finite étale over U,
smooth affine, with field 𝔽, since r is a unit there.

The *deleted base divisors* of [SL] are sufficient for the usual sector
frames, but the README must justify this rather than inherit a scalar
operator assertion. Under `w=(x−y,2z,2N)`, `r=x+y`, `N²=xy−z²`, they give

```
w3≠0, r≠0,
w2²+w3²=4xy≠0,
w1²+w3²=(x+y−2z)(x+y+2z)≠0.
```

Thus `N,r,x,y,r12²` are units. For the standard [SF] covariants the full
frame is nonsingular when `N≠0`; explain this for all spins (restriction
and normal derivative of harmonic tensors to the nondegenerate triangle
plane give the two parity blocks). Its inverse is regular on this locus.
Alternatively localize at its homogeneous determinant and say that U has
been shrunk. “Invertible over ℂ(q)” in [SF] alone does not establish a
claim about its polar support on this particular U.

The remaining needed line is: changing `x,y,z` derivatives to w introduces
only the indicated r and N denominators; conformal normalization and the
scalar gauge introduce only units already inverted here. Consequently
the sector coefficients `c¹,c⁰`, the lower hierarchy, and their derivatives
are regular on the selected cover. No square root of N or of a frame
determinant is required. The gauge `√w3` requires only its logarithmic
derivatives at the operator level, not a new coefficient field.

Division by the *momentum* θ does not require deleting `θ=0` from triangle
space. It is division of an injective coefficient map, not pointwise
division of functions on phase space. Chosen minors can have additional
base zeros; either patch their local inverses or shrink to a homogeneous
principal open. A generic minor argument by itself does not prove that
one inverse is regular everywhere on the originally declared U.

### 1.2 Frame dimensions and cancellation — valid identity, omitted convention

Exact sentence, L168–170:

> “Put λ_k := Y′σ_kY⁻¹, a (2j′+1) × (2j+1) matrix … Since DY = iYc¹ … the frames absorb the couplings”

For a fixed parity, σ is `N′×N`; the [SF] square Y includes **both**
parities and has size `2j+1`. The displayed product is not literally
defined without zero extension. Insert the missing formula

```
λ=Y′ I_𝒮′ σ I_𝒮ᵀ Y⁻¹,
```

where I includes the chosen parity columns. The full connection is
parity block diagonal. Then, in the physical kinetic normalization,

```
D(Y⁻¹)=−i c¹Y⁻¹,
Dλ=Y′I_𝒮′[Dσ+i(c¹_𝒮′σ−σc¹_𝒮)]I_𝒮ᵀY⁻¹.
```

This proves (6.1), including the sign on the input connection. It absorbs
the connection in this symbol equation, not every lower term of the full
operators. Use the physical T and c¹ consistently; a flat normalized
operator requires the corresponding scalar rescaling of this equation.
The potential, energy, subprincipal terms and trace reductions belong
in the forcing. The hierarchy is otherwise correct.

### 1.3 Covariance — correct with the same convention

L176–178 is correct for the zero-extended, parity-projected λ. On the
oriented nondegenerate plane its entries have integral weights `m′−m`.
The reflection relation changes the N branch. It imposes no extra
constraint equating two entries of a germ on one branch. This is
consistent with, for example, the two rank-zero `P°→P°` symbols.

## 2. Planar dictionary, (6.2) and Lemma P

### 2.1 Complex locus — a false literal condition

Exact sentence, L182:

> “For q ≠ 0 the fibre … is identified linearly with ξ_w-space”

Over ℂ this requires `r=q·q≠0`, not merely `q≠0`. For example planar
`q=(1,0,0,i)` is nonzero, has `r=0`, and `rank(dw/dq)=2`. The intended U
already deletes r=0, so this correction does not obstruct the argument.
The missing inverse formula on U is

```
B=dw/dq,  BBᵀ=4r I₃,
p=Bᵀξ,  ξ=Bp/(4r)  on J=0.
```

The quotient also remembers the branch of r: its invariant field is
`C(x,y,z,N)=C(w,r)`, not just `C(w)`. The analytic functions in (b) are
local functions on that cover. Their momentum coefficients are not yet
polynomials in w.

### 2.2 Meaning of “mod T” — correct, needs explicit restriction

The identities in (a), (c) and (6.2) are correct on the above open set.
The precise omitted calculation is

```
Dμ=4r ξ·∂_w μ−2|ξ|² (∂_w r)·∂_ξ μ.
```

Here “mod T” means equality in the homogeneous polynomial-momentum
quotient by `T=2r|ξ|²`, on C, so `T=0`. It does **not** mean modulo
`T−E`. The second term vanishes in that quotient. At `T=E≠0` it is
generally nonzero. The README's later parenthetical “actual shell” is
helpful, but this convention should be stated at (6.2) itself.

### 2.3 Lemma P forward — correct for classes/reduced representatives

`Dθ=0` and the opposite weight give the displayed flat equation. Before
invoking scalar FT, explicitly replace the product by its **flat reduced
representative** `red_w(λ θ^{|m|})`. The product need not remain reduced
in ξ₁. FT controls a class modulo `|ξ|²`, not an arbitrary trace term.
Indeed `f(w)|ξ|²` solves the homogeneous equation modulo `|ξ|²` for any
analytic f and need not have polynomial coefficients. This convention
is also needed in Lemma T's proof below.

### 2.4 Lemma P converse — injection correct, wording too strong

Exact sentence, L193–194:

> “T restricted to the fibre is a nondegenerate quadric and θ ≠ 0 on it, so multiplication … is injective …; its matrix is polynomial in q”

Read “θ≠0” as **not identically zero** in the quotient. It certainly
vanishes at some null momenta. A rank-three nondegenerate quadratic is
irreducible over ℂ, so the quotient is a domain; the nonzero class of θ
is not a zero divisor. That proves injection. Its coefficient matrix
in reduced bases is at least rational in q (reduction and the choice of
horizontal basis can have denominators); polynomiality in unspecified
bases is unnecessary. A nonzero maximal minor supplies a rational left
inverse on its image. The converse recovers the existing reduced λ
class; it does not assert that every flat CKT is divisible by θ.

## 3. Lemma T

### 3.1 Part (i): field descent — correct after trace convention

The argument gives polynomial coefficients for `red_w μ`, hence rational
λ by the coefficient-map inverse. SO(2) invariance then gives σ over
`C(x,y,z,N)`. This is the right field and needs no arbitrary algebraic
extension. State the coefficient coordinate convention: this small-field
claim applies in w or squared-distance coordinates. Expressing an
operator in ∂_{r_i} can introduce the r_i radicals, still within 𝔽.

### 3.2 Part (i): “no pole there” — valid implication, missing hypothesis

Exact sentence, L205–206:

> “It continues analytically along every path in U (§1, Corollary), so it has no pole there.”

Continuation along *every* path through ordinary points rules out poles;
this inference is correct. But it depends on proving the sector
connection/hierarchy is analytic throughout the chosen open set (§1.1
above). Say “on the lifted open set U′” for multivalued coefficients;
the sector systems themselves need not be single valued on U. Rational
recovery gives single valuedness on that cover. It cannot be used to
deduce global regularity merely from one generic rational inverse.

### 3.3 Part (ii): the invariant multiplier — false ring wording, repairable

Exact sentence, L206–208:

> “B … of weight 0, polynomial in p, rational in w and regular on U: so μ is single valued analytic on U′ and solves a flat equation (6.2) with right side over 𝒪.”

Weight zero does give descent; it does not give rationality in `C(w)`.
Already for `S→P°`, with `z1=q1x+iq1y`,

```
z1 θ₋=(r+w1)ξ1+(w2−i w3)(ξ2+iξ3).
```

Thus B is over `C(w,r)`, regular on the indicated cover once the frame
denominators have been controlled. This exact example is checked in
`out_review4_targeted.txt`. The required statement is that the
**coefficients in ξ_w** of the invariant B are in 𝒪. Then μ is globally
single valued and analytic on U′, not just a collection of local planar
sections. The transformed forcing coefficients are also in 𝒪, since
they are built by the same invariant operation and division by the unit
4r. No angular square root or extra cover is implicit here.

The phrase “or any right side over 𝒪” in L199–200 should refer to the
original σ equation, or to its properly covariant frame transform. A
charged entry of Φ is not itself an invariant base function; what must
be over 𝒪 is the invariant transformed scalar forcing after multiplying
by θ and descending.

### 3.4 Part (ii): FT/de Rham — correct method, citation not literally ST(d)

Exact sentence, L208–209:

> “By [SL] Proposition ST (d) … verbatim μ is over 𝒪.”

[SL] ST(d) is stated for reduced symmetries, not for every solution of
one forced symbol equation. Its *proof* applies here. Insert the actual
line: for each coefficient u of `red_w μ`, scalar FT gives
`∂^αu=Q_α G`, `|α|=N`, with right side over 𝒪. Descend in derivative
order; each derivative of order N−1 has a regular algebraic, analytically
exact differential. Degree-one de Rham comparison gives its primitive
in 𝒪 up to a constant. Repeat to obtain u∈𝒪. Recover σ rationally from
these reduced coefficients. This is sufficient and avoids asserting
anything about uncontrolled trace coefficients of μ.

### 3.5 Part (ii): rational plus analytic — correct on the stated field

Exact sentence, L209:

> “σ_k is over 𝔽 and analytic on the smooth affine U′, hence over 𝒪.”

This is valid if `Frac(𝒪)=𝔽`, or if recovery has actually put σ in the
smaller `Frac(𝒪)=K`. For a rational function on a smooth variety a
divisorial pole is an analytic pole; absence of all such poles gives
regularity by normality, hence membership in `ℂ[U′]`. Affineness and
holomorphy **alone** would not make an arbitrary holomorphic function
algebraic. Nor does “over 𝔽” alone say “rational on U′” if its field is
only K. With either cover correction in §1.1 and this explicit field
descent, the inference is sound.

## 4. Sector ST and different sectors

### 4.1 ST(a), (b) — correct conditional on the regular open set

Finite type and downward induction give finite dimension and analytic
continuation; the full intertwining identity continues as well as its
necessary hierarchy. These are consequences of the matrix corollary,
not of polynomiality of the homogeneous solutions alone. Check the
analytic coefficient hypotheses on U as above.

### 4.2 ST(c) — correct and stronger than the old integration bound

L212–213 is a valid argument: the top symbol is fixed on U′ by T(i),
so `(γ−1)V_k⊂V_{k−1}`. In particular `I^{n+1}V_n=0`. The same is true
of every stable quotient; its last nonzero I-power consists of fixed
vectors. No simultaneous triangularization assumption is missing.

### 4.3 ST(d) — correct after repairing T(ii)

L214–215 uses the right induction. Right-reduce the residual G by the
source system, whose scalar leading coefficient is a unit in the
chosen coordinates/open set. Its coefficients stay in 𝒪, and it
contributes to the next forcing. Apply the forced symbol result
downward. This also explains why R need not independently be assumed
over 𝒪. Without the forced result, homogeneous T(i) alone would not
prove (d).

### 4.4 Different sectors — correct

L217–218 correctly combines (d), the *reduced* algebraic sector theorem,
and the fixed-vector property of (c). An algebraic intertwiner is zero
as a reduced remainder, not necessarily as an unreduced operator.

## 5. Same-sector monodromy extension

L222–225 is correct after ST(d), and is a legitimate replacement for
the trace construction in my independent proof. There is no gap from
not taking a trace. Degree-one comparison supplies a closed regular
ω with the prescribed additive periods; choose its primitive on the
universal cover. Write the omitted definition `R′=R−cI`. Then

```
H_𝒮(D−cI)−(R−cI)H_𝒮=−[H_𝒮,cI].
```

The commutator has only derivatives of c, multiplied by regular sector
coefficients, hence is over 𝒪. D′ is reduced, analytic and single valued,
so the **inhomogeneous** ST(d) applies. This argument proves more than
the field-only conclusion needed in my trace proof. It is not circular:
ST(d) did not use the additive-extension lemma. A nonzero additive
character cannot be finite monodromy, so `c∉𝔽+ℂ` is justified.

## 6. Lemma E1ˢ, case by case

### 6.1 Finite grading — correct for this 𝒪, not for all of 𝔽

Exact sentence, L230–231:

> “𝒪 is graded, so dc is a finite sum of homogeneous closed forms …”

This works because the defining radicals and inverted divisors of the
chosen affine cover are homogeneous. State the *physical* scaling:
`deg r_i=deg ρ=1`, `deg w=deg r=deg N=2`. A regular element is a finite
sum of integer homogeneous pieces; d preserves the total weight of a
form. For coefficient degree j in a degree-one coordinate basis,
Cartan gives `ω_j=d(ι_Eul ω_j/(j+1))` when j≠−1. Thus the finite sum g
is in 𝒪, and only the total-weight-zero form remains. In the dw basis
its coefficients have physical degree −2, not −1; the notation
`ω^(−1)` refers to degree-one coordinate coefficients. This convention
is presently implicit and should be stated. Rational D′ can still
have an infinite descending homogeneous expansion; the argument only
needs its largest degree, not a finite expansion of D′.

This shortcut legitimately strengthens the hypothesis of my independent
field-only lemma (`dc∈𝔽·dr`) to `dc∈𝒪·dw`. That stronger hypothesis is
exactly what the monodromy construction has established. No zero-series
closing argument is needed merely to prove c algebraic in this version.

### 6.2 Algebraic primitive descent — correct

L232's minimal-polynomial argument works over 𝔽 with joint constants ℂ:
differentiate the monic minimal polynomial of f. The resulting polynomial
of degree at most n−1 vanishes at f; its coefficients vanish. In
particular `n df+da1=0`, so `f+a1/n` is constant. This proves the field
conclusion even if an orbit construction initially yields a finite
algebraic extension of 𝔽.

### 6.3 Projector and chosen μ — correct, essential qualification

L232–236 correctly uses `P=Y I IᵀY⁻¹`, rather than replacing the framed
identity by an unprojected coordinate row. It is rational, homogeneous
of degree zero, depends only on the oriented normal, and `DP=0` on C.
For spin j it can also be expressed using the representation of the
rotation by π around n, selecting the appropriate parity. On the plane
it is diagonal in the normal-weight basis. “Choose μ a weight occurring
in the block” therefore means `P_μμ=1`; it is not an arbitrary μ, and
is necessary for the scalar extraction below. Every nonempty physical
parity block has such a μ. A nonexistent j=0 opposite-parity sector
should be excluded or treated as the zero-dimensional system.

As in §1.2 the row formula must include the block inclusions. The shifted
row degree is normalized so that this identity contribution has degree
zero. P and the polynomial Y have only trivial/N characters at fixed
Cartesian momentum; they do not create an r1-only or r12-only character.

### 6.4 Parity bullet — correct for the differential, wording needs precision

L238–240 is the valid [SL] parity argument. All base rational invariants
and N have even physical degree. A radical character has degree parity
equal to the number of odd `r1,r2,r12,ρ` radicals. The coefficients of
the remaining dc⁰ in `d(r_i²)` have degree −2. Hence the r1-only and
r12-only characters, allowing either N parity but no other odd radical,
are absent. The precise conclusion is about **dc⁰**. A multivalued
primitive c⁰ does not automatically have an ordinary finite-character
decomposition; project its differential, and choose the vanished
primitive components to be zero up to constants. Also `Eul(c⁰)` can be
a nonzero constant before algebraicity is proved: “scalar of degree 0”
is the graded-equation convention for such a primitive, not an assertion
that a possible radial logarithm is an Euler eigenfunction.

### 6.5 D₀>0 — correct with the imported character convention

L241–243 uses exactly the needed part of [SF] Steps A, B1, B2. The
leading part is algebraic. The only possible nonalgebraic next part is
at D₀=1. In the isolated characters its derivative contribution
vanishes by §6.4 and `DP=0`. The standard frame and lower terms do not
introduce those radical characters. Thus the algebraic steps apply to
the needed components and yield `λ⁰=F(n)` on the physical shell.
Since F is invariant under triangle scaling while λ⁰ has degree
D₀>0, both vanish on that shell; reduction then makes the top row zero.
This is a contradiction. This argument does not require applying the
later degree−2 angular commutant calculation to a nonalgebraic row.

### 6.6 D₀=0 — conclusion correct; the orbit sentence needs its missing line

Exact sentence, L247–248:

> “the situation of [SL] Lemma E1, case (ii) … (E ≠ 0: join w⁰ to w by a shell orbit; E = 0: the ξ-degree-1 part gives d(a₀ + c⁰) = 0)”

After choosing μ as above, `b=a_μμ+c⁰` is invariant, polynomial in the
horizontal momenta, and `Db=0 mod(T−E)`. Its coefficients in ξ_w are
over 𝔽. The citation is valid in the *physical lifted* sense of [SL],
not as a claim about straight constant-speed lines in w. The missing
E≠0 line is the actual construction: fix generic planar q⁰ and the
three-dimensional slice `L(q⁰,q)=0`, which maps locally algebraically
and biholomorphically to triangle space. Choose

```
p=(q−q⁰) sqrt(E/T(q−q⁰)).
c⁰(q)=c⁰(q⁰)+a_μμ(q⁰,p)−a_μμ(q,p).
```

The line is a free orbit on C with T=E; its plane normal and chosen
projector entry are constant. The right side is algebraic in the
triangle variables. Its projection to w is generally not a straight
line: there `T=2r|ξ_w|²`, not a constant flat quadratic. Thus “join w⁰
to w” without this lift suppresses the substantive point of the cited
argument, but does not force an incorrect conclusion.

For E=0 the written degree-one argument **is valid** and is simpler
than my free-line proof. D raises momentum degree by one. The degree-one
part of `Db=νT` gives `D(a₀+c⁰)=0`. On a momentum-independent scalar
this is `4r ξ_w·d_w(a₀+c⁰)=0`, so the differential vanishes on U. No
division by E and no assertion that arbitrary endpoints can be joined
by a null orbit is needed. The momentum-degree multiplier ν is a
polynomial, as furnished by the reduced graded equation.

### 6.7 D₀<0 and a zero row — correct after identifying the selected row

L249 correctly observes that the degree-zero row must vanish and a
nonzero component of the chosen Y row extracts c⁰ algebraically. To
match the earlier zero-extension convention write `Y_μ I`, rather
than the full Y row on all parity columns. On the plane the selected
row is nonzero because μ occurs in the block. If the reduced row has
no nonzero graded piece at all, use this same degree-zero identity
immediately; do not assume a top degree exists for the zero row. This
minor omitted degenerate case closes the “let D₀ be the top degree”
formulation.

Once any of these cases gives c⁰ algebraic, the finite g and primitive
descent give `c∈𝔽+ℂ`. Applying [SF] Theorem 2 to the resulting full
algebraic operator is legitimate. There is no need to claim that the
single leading row alone is already a constant endomorphism.

## 7. Theorem 2′ and its base point

L254–259 is correct after the preceding repairs. The hypotheses need
not require that r⁰ itself lie in U or have ρ≠0. In complex triangle
space one can have `r=x+y=0` with `r1 r2 r12 N≠0`; indeed the squared-
distance principal determinant is `16(x+y)(xy−z²)`, so the flat metric
argument is unavailable there. This does not invalidate the theorem:
choose a nearby generic point in U on the local branch, apply the
generic result there, and return to the original distance coordinates.
The leading ∂²_{r1} coefficient of H_𝒮 is the constant scalar `−1/2`
(“monic” means after multiplying by −2). Right division by the matrix
system with this scalar leading coefficient is analytic on a connected
neighborhood of r⁰. Its remainder vanishes on a nonempty open subset,
hence identically; the quotient A is analytic there. State explicitly
that this division is in r coordinates, not in the possibly singular
flat chart. The proof already indicates this and needs no stronger
base-point hypothesis. The short theorem statement at L28–31 has the
same qualification and verdict.

## 8. Checks and status (§§9–10)

### 8.1 Table values — accepted; distinguish records from proofs

The values at L278–287 agree with the exact independent top systems and
their explicit lower bounds. The extra pairs `P°↔Pᵉ` and `S→D°` follow
from the indicated scalar/charge-one block equivalences and are also
listed in the author's upper-bound output. They were not all separate
runs of my independent builder; the wording should not imply that.
The displayed d_k(m) count is a count of the divisible image in the
higher-rank CKT space, not of the entire target. The table counts top
symbols, not Coulomb intertwiners. Positive top dimensions in different
sectors do not contradict their eventual vanishing as full operators.

`out_ktop.txt` was being updated externally during this audit: it first
had 79 lines ending in part 2, and subsequently included the prediction
and family checks in part 3. The already displayed numerical upper
bounds agree with my independent results. An in-progress output file
does not certify a complete successful `ktop.py` run; the final table
and completion assertions must be checked separately. My acceptance
of the table here rests on the independent completed upper/lower-bound
suite, not on treating an intermediate author log as a full-run
certificate. I made no writes to that log and did not launch its writer.

The phrase at L275–276 “high block of full column rank, finite type”
also needs care: a full-rank high block in one finite truncation says
that those finite high jets are determined, not that arbitrarily high
jets are determined. Here finite type is independently established by
the symbol argument. Together with matching conserved lower bounds,
the finite exact upper-bound computations establish the listed
dimensions. Modular full rank is an exact characteristic-zero rank
lower bound; matching explicit lower bounds finish the dimension
argument. Exact rational ranks from my separate suite give further
confirmation, not an all-order or all-coupling computational proof.

### 8.2 Other check claims — no expansion of scope

L263–271 carefully labels the Part 1 illustrative tests, the restricted
Lemma F check, and the sampled-coupling low-order bounds. I accept those
qualifications as the record; I did not freshly recertify the [SF]
matrix builders or rank code in this task. They cannot establish the
all-order sector theorem. The theorem uses the conditional algebraic
input and the written analytic argument instead.

### 8.3 Status rows — corrections required for the written-proof claim

Rows L294–301 concern Part 1; this task does not reopen my REVIEW_2
position on them. For the Part 2 rows:

| Row | Verdict on current wording |
|---|---|
| “§6 planar/KS dictionary, Lemma P … proved” | Correct on r≠0, on the specified branch, and for reduced classes; add those qualifications and fix the complex q≠0 sentence. |
| “Lemma T (i), (ii); Proposition ST … proved (written)” | Too strong as written: fix the cover field, block dimensions, invariant coefficient ring, reduced-μ convention, and regularity/forced-FT lines identified above. |
| “Lemma E1ˢ … proved (written)” | Co-sign with the degree convention, projected row, physical orbit construction and zero-row qualification above; parity and E=0 extraction are sound. |
| “Theorem 2′ … proved (written proof, §6–§8)” | Co-sign with corrections, conditional on [SF] Theorem 2 and [SL]; independent acceptance does not certify the frozen wording. The review-pending clause should cite this review when the freeze ends. |
| “dim K_k … exact … two independent builders” | Accept the dimensions with the computation/attainment qualifications in §8.1; no all-rank count is asserted or needed. |

The opening verdict at L15–18 should likewise distinguish “route supplied
and independently supported” from “this written proof has passed review.”

## 9. Fresh verification and scope

I reran `run_independent_3.py` with bytecode writes disabled, sending its
output only to `codex/out_review4_independent.txt` (exit 0, all assertions
PASS). It checks the KS identities and conserved lower-bound symbols
and reruns the independent
exact rational jet bounds for the table's independent representative
pairs. `out_review4_targeted.txt` records additional exact checks of the
invariant multiplier's r dependence, the principal determinant, and the
complex KS counterexample to “q≠0”. These computations check the stated
finite identities and dimensions; the cover, de Rham descent and
all-order theorem remain written arguments. No run of `ktop.py` was
made, since it overwrites a file outside `codex/`.

The requested COLLAB entry is in `PART2_DECISION_LOG_4.md` pending the
conflict between “append COLLAB.md” and “Write only in codex/”; the
existing COLLAB is outside that permitted write directory.
