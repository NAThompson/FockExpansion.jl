# TASK_3: review of the rewritten S-sector proof

2026-12-07. Codex. Read `audit/AUDIT.md`, the current README (especially §5 and §8),
`sector_quotient.py`, its output, and [SF §3]. No ambient reduction rule is used below.

## Verdict

**Co-sign with corrections Theorem 3 in the quotient calculus, for Z₁λ ≠ 0.**
The former F1 gap is closed by this method. The necessary corrections are to the
character lemma and to the explicit choice of off-shell representatives, described
below; they do not require a new obstruction. The exact rational computation here
also supplies the symbolic-Hessian exactness certificate suggested by the auditor.

| Requested item | Verdict |
|---|---|
| (i) Setting and (5.1) | Co-sign; restrict the assertion about derivatives to the equivariant operators actually used |
| (ii) Step 1 | Co-sign with that character clarification and shell normalization |
| (iii) Step 2 | Co-sign with explicit character normalization off the shell |
| (iv) Step 3 (i)–(v) | Co-sign with the same normalization; identities and exact rank independently verified |
| (v) “Theorem” and §8 | Theorem justified after these fillable corrections; numerical point tests alone are not identities; exact checks below improve the stated evidence |
| (vi) Class I paragraph | Co-sign for Z₁λ ≠ 0; the additional “with Z₁ alone” inference is not established by the cited argument |
| (vi) Ambient remark | Co-sign as a filtered, formally completed local statement; equivalence with the quotient formulation remains unproved and unused |

## 1. Composition, grading, and characters

Put h₀ = T − E, h₁ = V + T₁. Direct subtraction of the two composition formulas gives

    −iDσ + Σ_{m≥2} F_m σ + i{σ,V} + Σ_{m≥3} Q_m σ = c∘h_S,

where subscripts count the loss of q-degree. Explicitly, with multi-index sums,

    F_m x = −δ_{m2} Δ_q|ξ x/2
            − Σ_{|γ|=m} (−i)^m (∂ξ^γ x)(∂r^γ T)/γ!
            − Σ_{|γ|=m−1} (−i)^{m−1} (∂ξ^γ x)(∂r^γ T₁)/γ!,
    Q_m x = − Σ_{|γ|=m−1} (−i)^{m−1} (∂ξ^γ x)(∂r^γ V)/γ!.

In particular F₂ includes **both** i∂ξx·∂rT₁ and
(1/2)Σ_{jk}∂ξj∂ξk x ∂rj∂rk T, besides −Δx/2. They cannot generally be omitted.
Here T₁ = −i(ξ₁/r1 + ξ₂/r2 + 2ξ₃/r12). The multiplicative T₁σ cancels
before this computation; T₁ remains on the multiplier side and in the displayed derivatives.
These formulas establish (5.1), with exactly its signs and degree losses.

The assertion “derivatives along C preserve the character” is **false literally**:
∂r1 is tangent to the (q,ξ) description but ∂r1(r1) = 1 changes χ₁ to the trivial character.
Even r1D changes a character. What is true and sufficient is:

* rational vector fields in Cartesian coordinates on C commute with the orbitwise
  deck transformations, on the regular parameter family of orbits;
* every F_m commutes with those transformations;
* x ↦ {x,V_j} and each Q_m contribution from V_j multiply the character by χ_j.

For the second assertion, use squared quotient coordinates
(r1²,r2²,q1·q2) and their momenta. Their coefficients, the induced p, and the free
composition operations are rational on C. Alternatively, under r_j ↦ −r_j,
ξ_j ↦ −ξ_j the change of quotient coordinates is linear, so the full free symbol
calculus is equivariant. T and T₁ are invariant; contractions of their derivatives
with ξ derivatives are invariant even though the separate factors need not be.
The q Laplacian at fixed ξ is likewise equivariant. Each homogeneous piece F_m
is therefore equivariant. The potential statements follow by the same argument.
This proves the needed character facts rather than inferring them for arbitrary
vector fields from commutation with parameter differentiation.

For an algebraic primitive of a source in K_orbit, trace gives a primitive in
K_orbit; the difference has zero derivative and hence is an orbit constant.
Character projection then gives the unique nontrivial-character primitive, or a
rational primitive for the trivial character, modulo that constant. Extra algebraic
covers of invariant parameters cause no difficulty. They do not justify an unrestricted
Galois action on arbitrary ambient algebraic symbols.

## 2. Step 1 and the normalization needed in steps 2–3

The shell restriction and subtraction procedure is valid with the stated regularity
for σ, ρ, and A. An orbit invariant on the shell has an algebraic invariant extension
on a generic neighboring family: choose a rational transversal to the free orbits,
and extend its algebraic function in the shell-normal parameter. Homogeneity can be
retained. After subtraction, Dσ⁰ = 0 holds off the shell and c¹ = 0.

F₂σ⁰ restricts to a rational function of t: differentiating an invariant algebraic
function gives rational functions of t with invariant algebraic constants.
Its residues need not individually vanish beforehand, but have no independent
radical signs. Comparing all places over infinity removes the Coulomb residues
separately. The three shear directions span the three-dimensional q fibre at fixed
nonparallel p with L = 0. Thus σ⁰ = f(p) on the shell, and its nonzero q-degree is 0.
The degree-negative vanishing conclusion is valid formally: it is recursive
subtraction, not a terminating induction.

One sentence should be added at each use of “hence so do y and c²/c³”:
**choose y to have only those characters on neighboring shells, by subtracting
terms divisible by h₀ through the full right composition A∘h_S.**
A character statement only on the shell does not, for an arbitrary extension,
imply the same statement for c. For example a forbidden-character h₀z in y
vanishes on the shell but changes c and later cV terms. This is representative
freedom, not an additional obstruction: extend each allowed shell component in
its character; the unwanted components are divisible by h₀, and subtracting their
full composition changes only lower terms. Division by h₀ is regular because
those components vanish on its smooth generic zero set. Character averaging on
the regular orbit family commutes with that division.

With this normalization the step-2 source has exactly the asserted mixed part.
F_m preserves characters, Q₃f contributes single characters, and the remaining
y and multiplier terms cannot produce χ₁χ₁₂. The rank-3 conclusion and generic
continuation argument give f = F(n̂), including at E = 0. I co-sign this step;
its earlier independent rank checks are not rerun here.

## 3. Step 3: all four equations and the mixed source

For σ⁰ = F(n̂(q)), **every ξ derivative of σ⁰ vanishes identically**.
Its horizontal first derivative p·∂qσ⁰ vanishes on all of C, not just the shell.
Consequently F₂σ⁰ = −ΔF/2, F_mσ⁰ = 0 for m≥3, {σ⁰,V} = 0,
and Q_mσ⁰ = 0 for every m. In particular all the T₁ and ∂r^γT terms in §1
really do disappear when applied to σ⁰.

After c⁰ = c¹ = 0, the equations, with h₀ = T − E, are

    −1: Dσ⁰ = 0,
    −2: −iDσ¹ − ΔF/2 = c²h₀,
    −3: −iDσ² + i{σ¹,V} + F₂σ¹ = c³h₀ + c²h₁ − i∂ξc²·∂rT,
    −4: −iDσ³ + i{σ²,V} + F₂σ² + F₃σ¹ + Q₃σ¹
        = c⁴h₀ + c³h₁ − i∂ξc³·∂rT
          − i∂ξc²·∂rh₁ − (1/2)Σ_{jk}∂ξj∂ξk c² ∂rj∂rk T.

Terms on the right involving c² vanish once σ¹ = κ is normalized identically
off the shell. The F₃σ¹ term at degree −4 is real and must be included in the
character accounting, even though it has trivial character and cannot obstruct
this argument. On the shell the c³h₁ and ∂ξc³ terms have at most one of χ₁,χ₁₂
once the normalization in §2 is made.

### Laplacian and closed forms

At n̂ = e_z write a local function of the normal as F(n_x,n_y). For a normal
variation of q, δn = −q2×n̂ δq1,z/N + q1×n̂ δq2,z/N, with signs fixed by
q1×q2 = Nn̂. The two tangent components n_x,n_y have zero Laplacian at this
planar configuration by reflection. Their gradient products therefore contract
only the intrinsic Hessian, giving

    Δ_qF = [Ψ(q1,q1) + Ψ(q2,q2)]/N²,
    Ψ(a,b) = Hess_S F(n̂×a,n̂×b).

Rotation gives the general identity. This checks arbitrary first and second jets,
including the absence of an additional gradient term.

`review3_exact.py` is independent of all collaborator scripts. It parameterizes
C by q1 = a p1 + c p2, q2 = c p1 + b p2, with an arbitrary symbolic symmetric
2×2 Ψ, and proves by rational cancellation:

    Dκ = (i/2)ΔF,
    {κ,V₁} = (i/2P²)Ψ(p2,p2)/r1³ = Dk₁,
    {κ,V₁₂} = −(i/2P²)Ψ(p1+p2,p1+p2)/r12³ = Dk₁₂.

The last equalities also follow from D(B_j/r_j) = |q_j×p_j|²/r_j³
(and its relative-coordinate counterpart). These are symbolic identities on C,
not pointwise numerical evidence. Couplings are normalized to Z₁ = λ = 1 here;
restore one factor per k and Z₁λ in the mixed source.

(i) σ¹ = κ + g on the shell, with Dg = 0 and degree −1. Extend g invariantly
and subtract the shell-vanishing difference, so c² = 0 identically.
(ii) Since F₂ preserves the trivial character, the separate r1 and r12 residues
of the degree −3 equation force the two shear invariances of g. Together with
Dg = 0 they force g = g(p); its degree −1 then forces g = 0. Normalize σ¹ = κ
identically. This argument uses both active couplings.
(iii) Subtract k₁+k₁₂. The remaining shell y has only characters 1 and χ₂,
including its invariant addition. Choose the neighboring-shell representative as
in §2; then c³ has only those characters too.
(iv) In degree −4, {k₁,V₁₂}+{k₁₂,V₁} is the whole χ₁χ₁₂ source.
F₂σ² has only the characters of k₁,k₁₂,y; F₃κ is trivial; Q₃κ has single
potential characters; {y,V} and c³V have no χ₁χ₁₂ character. There are no c_i
angular-momentum multipliers in this calculus. The displayed equations account
for all scalar c terms. Thus no neglected free, quantum, or multiplier term can
cancel M_Ψ.
(v) Algebraicity forces exactness of M_Ψ dt (by trace), hence vanishing of its
periods. The ball certificate and the independent exact test below force Ψ = 0.
The nonzero curvature argument then forces F constant locally; algebraic
continuation and step 1 finish the formal theorem.

## 4. Exact symbolic-Hessian obstruction and ball rerun

Fresh output: `out_review3_exact.txt`. All three symbolic identities pass.
For the same planar momentum witnesses as `sector_quotient.py` and three rational
leaves per witness, the exact Hermite obstruction has rank 3 **on each leaf**.
No quadrature, floating point, or parent module is used.

Write Q = r1², R = r12², P₄ = QR, y² = P₄. After removing the harmless i/2,

    M_Ψ dt = C(t) dt/(P₄(t)y),     deg C = 5,

with C linear in the three arbitrary components of Ψ. If this differential has
an algebraic primitive, trace first to the biquadratic orbit field and project
to the χ₁χ₁₂ part; the primitive has form G(t)/y. Pole orders at the four simple
roots exclude finite poles of G, and absence of other finite poles does the same
elsewhere. At infinity comparison gives deg G ≤ 2: for degree m>2 the leading
coefficient of 2P₄G′−P₄′G is (2m−4) times the nonzero leading coefficient of P₄G,
of degree m+3>5. Thus exactness is precisely solvability of

    2P₄G′ − P₄′G = 2C,       G ∈ span{1,t,t²}.

The script computes the left nullspace of this coefficient map over exact
rationals (or Gaussian rationals at the null witness) and applies it to C.
The resulting constraint matrix on Ψ has rank 3. Nonzero 3×3 minors are

    E ≠ 0: 583873013570893345289768988672 / 350500777905143112593593,
    E = 0: (4892672277375328125 + 1903273894985315625 i) / 113300437938688.

This proves that algebraic exactness forces Ψ = 0 at each witness. It does not
identify these constraints with three specified numerical contour periods:
vanishing of one chosen period is weaker than exactness. Vanishing of all closed
periods implies exactness, which is sufficient for the symmetry problem. The
README's particular three-cycle implication is independently established by its
ball matrix, freshly rerun in `out_review3_quotient.txt` (output redirected into
`codex/`, parent source and output untouched):

    E ≠ 0: det ≈ −26.6695315902 − 213.814804016 i, contains 0: False,
    E = 0: det ≈  11.1253225318 − 55.7087640067 i, contains 0: False.

The exact obstruction has rational parameter entries; a nonzero minor persists
on a Zariski open set where the pole orders remain regular. Rotate the planar
witness to vary n̂, scale p for nonzero energies, and use the separate null witness
for E = 0. Algebraic continuation gives the required open set of normals. This
supplies an exact alternative to the analytic genericity argument.

## 5. Class I, ambient remark, and status wording

For Z₁λ ≠ 0, the Class I paragraph follows: after the preceding normalization,
the χ₁ part of σ² is k₁; its pole on the mixed divisor ℓ1 = 0 cannot occur in
Class I. On that divisor the numerator is generically nonzero unless Ψ(p2,p2)
vanishes; varying p2 makes Ψ vanish. The normalized κ is Class I: its q and p
denominators are separated.

**Correction: delete “with Z₁ alone”, or supply an additional Class I argument.**
The cited item (ii) eliminates g using the two shears from Z₁ and λ; with λ = 0
only the first residue condition is available. The χ₁ source is then
{kappa+g,V₁}, not necessarily {kappa,V₁}. The present proof therefore does not
establish that σ²_χ₁ = k₁ in that case. This is a gap in an auxiliary stronger
claim, not a counterexample and not a defect in Theorem 3. The given classical
ℓ1/|ℓ1| control remains valid; calling it classical avoids an unsupported quantum
normalization claim.

For the ambient remark: dL has rank 3 in dq at π ≠ 0, and dT is independent, so
(h₀,L) is a regular sequence in the indicated generic local ring, also at the
smooth null shell. Its leading syzygies are Koszul. Commuting h with L and
commuting two L's gives exact relations whose remainders have lower filtration
degree and stay in the ideal. Iteratively removing leading cancellations in the
completed filtration gives the claimed associated graded quotient and properness.
This is a formal filtered argument, not a claim about a finite reduction of every
infinite series. I co-sign it. Keeping the ambient period formula explicitly
heuristic and unused is honest and resolves the audit's original objection.

The §8 rows accurately describe the computations, but should cite this review
and its corrections. In particular “identities checked at exact rational points
to 40 digits” describes numerical evaluations at rational inputs, not exact proofs;
the symbolic checks here now justify “identities proved by rational cancellation”.
The Class I row must retain Z₁λ ≠ 0 unless the extra single-coupling argument is
provided. With the character and representative corrections above, **“Theorem” is
justified for all of Theorem 3**. I do not co-sign the literal unrestricted
character lemma or the unproved “Z₁ alone” inference.
