# Symmetry operators of the helium S-state equation at all orders

    H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E   on functions of (r1, r2, r12)
    (equivalently Δ₄ − U of `../symmetry`, or Δ₃ − Ũ; the three differ by a factor and a gauge)

S is a symmetry if HS = RH for some operator R; trivial ones are S = AH + const.
`../symmetry` and `../r4/third_order` showed there is none of order ≤ 3. This directory settles
all orders in a stated coefficient class, and orders ≤ 6 with no assumption on the coefficients.
The proof was reviewed twice by Codex (`codex/REVIEW.md`, `codex/REVIEW_2.md`); this version
incorporates both sets of corrections (§9).

## Result

**Theorem.** Let Z₁ ≠ 0 and λ ≠ 0 (Z₂ and E ∈ ℂ arbitrary: helium at E₀, at E = 0, H⁻, one
nucleus switched off, any couplings). Let H be the operator above in the coordinates
(r1, r2, r12), and let S be a differential operator of any finite order whose coefficients
lie in 𝔽 = ℂ(r1, r2, r12, w3, ρ) (w3 = 4·area of the triangle, ρ = √(r1² + r2²); 𝔽 contains
the rational functions of the distances and all polynomials in w and |w|^{1/2}). If HS = RH,
then S = AH + κ with κ ∈ ℂ and A with coefficients in 𝔽.

Status: **proved**; written proof in §1–§3, co-signed by Codex in its second pass subject to
one sign correction in §3, now made; not machine-checked. Every explicit formula is verified symbolically, the
conclusion of §3 by exact linear algebra for all candidates of momentum degree ≤ 5, and the
theorem is confirmed for orders ≤ 6 by the computation of §6, which does not use it.

**Computation (independent of the theorem).** For n ≤ 6 and the sampled couplings with a
nucleus and the e–e term (helium at E₀ and at E = 0, H⁻, (Z₁, λ) at E = 0; for n ≤ 5 also
(E, Z₁, λ) and one generic choice) there is no nontrivial symmetry of order ≤ n with
coefficients analytic near the base point, with no restriction on the class. Certified in
characteristic zero by three exact ingredients (§6): the 2|α|-jet injectivity lemma (n ≤ 6),
a modular lower bound for the rank of the full matrix, and exact rational kernel vectors
pinning the rank of the high-jet block. It extends to any open set and to a Zariski-open set
of couplings (§6), not to every complex coupling.

**What is not proved.** For orders ≥ 7, coefficients outside 𝔽: logarithms (ln ρ), non-integer
powers, or any locally analytic multivalued coefficient (§8). The Morales–Ramis corollary of
§5 is not a complete proof.

**How the proposed route fared.** Route 1+2 (semiclassical limit + Morales–Ramis) does not
reach the fixed-energy statement, for three separate reasons (§5). What works is a different
limit: large r at fixed E is *perturbation theory about free motion*, the first-order
(Poincaré-type) equation integrates in closed form along straight lines, and the two
conditions "no logarithm" and "polynomial in the momenta" kill every candidate, uniformly in
the order. This is route 3 carried out in ℝ⁶ (where E is just the energy shell) instead of ℝ⁴.

| step | statement | status |
|---|---|---|
| A (§2) | a nontrivial reduced symmetry gives (s⁰, s¹) solving the classical first-order transport equation on the shell T = E, one equation per Coulomb term | proved |
| B1 (§3) | residues ⇒ s⁰ commutes with p1², p2², p1·p2 on the shell ⇒ s⁰ = polynomial f(a, b, c, π) there | proved; formulas verified symbolically |
| B2 (§3) | s¹ polynomial in the momenta ⇒ f constant on the shell | proved; verified by exact linear algebra to degree 5 at E ≠ 0 and E = 0 |
| controls (§4) | one Coulomb axis: the transport test leaves the known symmetries and is ≥ the true count at every order ≤ 5 | verified |
| C (§6) | orders ≤ 6, analytic coefficients, sampled couplings with a nucleus and 1/r12 | certified over ℚ: injectivity lemma (n ≤ 6, exact), rank_p(M) as lower bound, exact high-only kernel vectors (N = 161, 340, 615, 1006, 1533) bounding rank_ℚ(M_hi); not yet seen by Codex |
| D (§5) | classical: no extra meromorphic integral near the Wannier orbit, 9 − 8λ = 191/7 and −1/7 for Z = 2 | λ's exact; conclusion **not fully proved** (Galois blocks and reduction step, §5, §9) |

## 1. Setting

* **Phase space.** Everything is done on the rotational quotient: the cotangent bundle of
  the space of triangles, coordinates r = (r1, r2, r12), conjugate momenta ξ. For explicit
  formulas we use its planar Cartesian lift (for L = 0 the motion is planar): q1, q2 ∈ ℂ²,
  p1, p2 ∈ ℂ², L = q1∧p1 + q2∧p2 = 0, T = ½(p1² + p2²). Rotation-invariant functions on
  {L = 0} are the functions on the quotient, and Poisson brackets of invariant functions may
  be computed upstairs (a multiple of L added to a function changes its Hamiltonian field by
  a rotation, which annihilates invariant functions). For fixed non-collinear q the momenta
  with L(q, p) = 0 form a 3-dimensional space Π_q, linearly isomorphic to ξ-space, so
  "polynomial in ξ" = "polynomial on Π_q".
* **Coefficient field.** 𝔽 is closed under differentiation and is the same in the coordinates
  r, w or x of `../symmetry` (the Jacobians are in 𝔽). The theorem is stated for H as
  displayed. It transfers to fH for f ∈ 𝔽 (e.g. f = −1/(2ρ²), which gives Δ₄ − U) and to
  gHg⁻¹ when the logarithmic derivatives of g are in 𝔽 (e.g. g = √w3, which gives Δ₃ − Ũ):
  these are the equivalences used. It is not claimed for H multiplied by a factor outside 𝔽;
  then "A has coefficients in 𝔽" would have to be reformulated.
* **Characters.** r1², r2², r12², w3², ρ² are polynomials in the squared distances with
  independent square classes, so 𝔽 is Galois over 𝔽₀ = ℂ(r1², r2², r12²) with group (ℤ₂)⁵.
  The sign changes act on phase space by their cotangent lifts (ξ₁ → −ξ₁ with r1 → −r1).
  The kinetic operator in Hylleraas form is invariant; −Z₁/r1 is odd under the first sign
  change and even under the others, etc. Every operator and symbol splits into 32 character
  components.
* **Filtration at infinity.** deg(a(r)∂^α) := homogeneity degree of a; the differential
  order plays no role. Every element of 𝔽 has an expansion in homogeneous elements of 𝔽 of
  degrees d, d − 1, …, with a largest nonzero degree. H = (T̂₂ − E) [degree 0] +
  (T̂₁ + V) [degree −1], T̂₂ the second-order part of −½Δ. So r → ∞ at fixed E is "free motion
  on the shell T = E, V a perturbation", for every E including 0. (At small r the
  corrections go the other way: that is the Fock regime.)
* **Symbols.** The symbol of a(r)∂^α is a(r)(iξ)^α, so that −½Δ has leading symbol
  T(r, ξ) = ½g^{ij}ξᵢξⱼ, real. Composition: A∘B = Σ_γ ((−i)^{|γ|}/γ!) ∂_ξ^γA ∂_r^γB. Each
  derivative falling on a coefficient lowers the degree by one. {A, B} := ∂_ξA·∂_rB −
  ∂_rA·∂_ξB, X_A := {A, ·}.
* **Reduced form.** The coefficient of ∂²/∂r1² in H is the constant −½, so every S is
  uniquely AH + S_red with S_red of degree ≤ 1 in ∂/∂r1 and A, S_red with coefficients in 𝔽.
  Only constants are both reduced and trivial. T − E is quadratic in ξ₁ with constant leading
  coefficient, so a symbol of degree ≤ 1 in ξ₁ that is divisible by T − E is zero. The sign
  changes preserve the reduced form; every character component and every homogeneous
  component of a reduced symbol is reduced.

## 2. Step A: from the operator to a first-order transport problem (proved)

Let S ≠ 0 be a reduced symmetry, d the largest homogeneous degree occurring in its
coefficients, s⁰(r, ξ) the symbol of the degree-d part (all differential orders together;
lower orders of S are inside s⁰, nothing is dropped), s¹ that of the degree d − 1 part;
ρ⁰, ρ¹ the same for R, h⁻¹ = V + (symbol of T̂₁). The graded parts of HS = RH are

    degree d:      (T − E)s⁰ = ρ⁰(T − E)                               ⇒ ρ⁰ = s⁰
    degree d − 1:  −i{T, s⁰} = (ρ¹ − s¹)(T − E)                        (h⁻¹s⁰ cancels)
                   ⇒ {T, s⁰} = m·(T − E),  ρ¹ − s¹ = −i m,  m polynomial in ξ
    degree d − 2:  {T, s¹} + {V, s⁰} − m V + Q(s⁰) ≡ 0   mod (T − E)

Q(s⁰) collects the terms without V: second-order composition terms of T with s⁰, and the
terms with T̂₁ and m. Derivatives of V of order ≥ 2 enter only at lower degree.

*Characters of s⁰.* Restricted to the shell, each character component s⁰_χ is constant along
free orbits. On the planar lift a generic free orbit is a line q_i + t p_i, on which r1², r2²,
r12² are quadratic polynomials in t with simple, pairwise distinct roots, ρ² is quadratic
(linear if E = 0) with simple roots distinct from those, and w3 ∝ q1∧q2 is a polynomial in t.
A component whose character involves r1, r2, r12 or ρ is (product of those radicals) ×
(rational in t); if it were a nonzero constant, its square would be a nonzero constant with
odd valuation at an uncancelled simple root. So s⁰_χ vanishes on the shell, hence is divisible
by T − E, hence is zero because it is reduced. **Only the trivial and the w3 character occur
in s⁰** (scalars and pseudo-scalars), for the representative itself and not only on the
shell; the same follows for m, since T is invariant.

*Projection.* Q(s⁰) is built from s⁰, m and the invariant kinetic operator, so it has no
component odd in r1. The r1-odd part of the degree d − 2 equation is therefore

    (★)   X_T s¹₁ ≡ Y V₁ + m V₁   mod (T − E),     Y := X_{s⁰},   V₁ = −Z₁/r1,

where s¹₁ is the sum of the components of s¹ odd in r1 and even in r2, r12, ρ: it is r1 ×
(function even in r1), polynomial in ξ. (−{V₁, s⁰} = Y V₁.) The same holds for r2 and r12.
(★) is the first-order equation for a classical integral s⁰ + s¹ + … of T + V on the single
energy surface T + V = E; the quantum terms have dropped out by parity. The whole theorem is:
(★) for one nucleus and for r12 forces s⁰ ∈ ℂ.

## 3. Step B: the transport equations have no solution (proved)

Notation on the planar lift: D := X_T = p1·∂_{q1} + p2·∂_{q2}; a = p1², b = p2², c = p1·p2,
π = p1∧p2, ℓ = q1∧p1, B₁ = q1·p1, Q₁ = q1² = r1². Then Da = 0, DB₁ = a, DQ₁ = 2B₁.
On the shell, [D, Y] = X_{m(T−E)} = m D, i.e. for every invariant G

    D(YG) = Y(DG) + m·DG.                                             (1)

**B1. Residues.** By (1), D(Ya) = 0 and D(YB₁) = Ya + ma. Put

    τ := (YB₁ − (B₁/a)·Ya)/a,     so that Dτ = m.

τ is a rational function on the lift (s⁰ has only the two surviving characters, so Ya and YB₁
are rational in q, p); no logarithm enters. Put P := YQ₁ − τ·DQ₁. By (1), DP = Y(2B₁) − 2aτ,
D²P = 2Ya, D³P = 0: along a line P is a quadratic polynomial in t with leading coefficient Ya.
From (★), with V₁ = −Z₁Q₁^{−1/2},

    D(s¹₁ − τV₁) = (Z₁/2)·P/Q₁^{3/2}.

On a generic line of the shell (a ≠ 0, Q₁ with simple roots) both s¹₁ and τV₁ are z × (rational
in t) on the curve z² = Q₁(t), a rational curve with two points at infinity. The differential
of a rational function has zero residues; the right side times dt has residue
±(Z₁/2)·Ya/a^{3/2} at the points at infinity. Hence **Ya = {s⁰, a} = 0 on the shell**. The
same with q = q1 − q2, v = p1 − p2 for the e–e term gives Y(a + b − 2c) = 0, and Y(a + b) = 0
because the shell is preserved. So Ya = Yb = Yc = 0 on the shell; one nucleus and the e–e
term suffice. E = 0 is included: take lines with p1² + p2² = 0, a ≠ 0, |p1 − p2|² ≠ 0.
(Each charge is isolated by its character, so different Coulomb logarithms are never
compared.)

**Descent to the momenta.** X_a, X_b, X_c are the constant shears ∂_q along (2p1, 0),
(0, 2p2), (p2, p1). For π ≠ 0 these are independent and tangent to the hyperplane
{q : L(q, p) = 0} of q-space, which is 3-dimensional; so they span it. A rational function
killed by all three is constant on that hyperplane: s⁰ restricted to the shell is a rational
function f of p alone, on M_E = {p ∈ ℂ⁴ : ½(p1² + p2²) = E} (dimension 3), invariant under
rotations. (Dimensions: {L = 0} has dimension 7, its quotient by rotations 6, a shell 5;
modulo the shears 3, resp. 2 on a shell.)

**f is a polynomial.** Let G(q) be a common denominator of the coefficients of s⁰, so s⁰ is
polynomial in p for G(q) ≠ 0. Suppose f has a pole along an irreducible divisor 𝒟 ⊂ M_E; near
a generic (smooth) point p⁰ of 𝒟 write f = A/B with B = 0 on 𝒟 and A(p⁰) ≠ 0. The hyperplane
{q : L(q, p) = 0} lies in {G = 0} only if its linear equation divides G; G has finitely many
linear factors and p ↦ L(·, p) is injective, so this happens for p on finitely many lines,
which cannot contain the surface 𝒟. Hence there is q⁰ with L(q⁰, p⁰) = 0, G(q⁰) ≠ 0. The
identity B(p)·s⁰(q, p) = A(p) holds on the incidence variety {L = 0, p ∈ M_E, G ≠ 0} and
gives 0 = A(p⁰) at (q⁰, p⁰): contradiction. So f has no polar divisor. M_E is a smooth affine
quadric for E ≠ 0 and, for E = 0, the 3-dimensional nondegenerate quadric cone, which is
normal (hypersurface, singular only at the origin); on a normal variety a rational function
without polar divisor is regular. So f is the restriction of a polynomial; averaging over
SO(2, ℂ) makes it invariant, i.e. a polynomial in a, b, c, π (ab = c² + π²). Then s⁰ − f
vanishes on the shell, s⁰ − f = k·(T − E) with k polynomial in ξ over 𝔽 (division by a monic
quadratic in ξ₁). Replacing s⁰ by the exact free integral f changes the right side of (★) by
−D(kV₁) on the shell (with s⁰ = f + k(T − E): m = Dk and Ys⁰V₁ + mV₁ = X_fV₁ + D(kV₁)), so s¹₁
is replaced by s¹₁ − kV₁, still r1 × (even), polynomial in ξ; and now m = 0, and τ = 0 may be
chosen (the formula above need not vanish, e.g. τ = 2 for f = a; B2 does not use τ).

**B2. Poles in the momenta.** For f = f(p), u := ∂f/∂p1 is constant along D and (★) reads
D s¹₁ = Z₁(q1·u)/r1³. One solution is (planar Lagrange identity; verified symbolically)

    s¹₁ = −Z₁ (q1∧u)/(ℓ r1),      and for the pair   s¹₁₂ = λ (q∧w)/((q∧v) r12),
                                   w := ∂f/∂p1 − ∂f/∂p2.

It is the only one in its character: the difference of two solutions is a flow invariant
odd in r1, excluded as in §2. So the pole at ℓ = 0 cannot be hidden by adding a free integral,
and ℓ·r1·s¹₁ = −Z₁ q1∧u holds wherever s¹₁ is regular in q.

*Nuclear divisor.* Take p ∈ M_E with π ≠ 0 and q1 = αp1, q2 = βp2, α, β ≠ 0. Then L = 0,
ℓ = 0, q is not collinear, and for generic (p, α, β) the coefficients of s¹₁ are regular at q
(these q are dense in q-space). The identity gives q1∧u = 0, i.e. p1∧∂f/∂p1 = 0, i.e.

    (π∂_c − c∂_π) f = 0    on a dense subset of M_E, hence identically.

π∂_c − c∂_π generates the rotations of (c, π) at fixed a, b; its polynomial invariants modulo
c² + π² = ab are ℂ[a, b]. On the shell: f = φ(a − b).

*Electron–electron divisor.* Now w = 2φ′·P with P = p1 + p2. Take p ∈ M_E with π ≠ 0, t ≠ 0,
q = q1 − q2 = t v, and q2 with q2∧P = −tπ (its component along P free). Then L = 0, q∧v = 0,
and q∧P = 2tπ ≠ 0. The identity (q∧v)·r12·s¹₁₂ = λ q∧w gives φ′(a − b)·2tπ = 0 on a dense set:
φ′ = 0. So **f is constant on the shell.** ∎ (B)

In words: the nuclear term tolerates only functions of the two one-electron energies, the
e–e term only functions of the relative and centre-of-mass energies; on a shell the only
common ones are constants.

**Proof of the theorem.** Let S be a nonzero reduced symmetry and d the largest homogeneous
degree of its coefficients. By A and B, s⁰ − κ ∈ (T − E) for a constant κ; s⁰ − κ is reduced,
so s⁰ = κ, and since s⁰ ≠ 0 has degree d, d = 0. Then S − κ is a reduced symmetry whose
largest degree, if it is nonzero, is < 0; the same argument would give that degree = 0.
Hence S = κ. There is no induction on the differential order and no infinite subtraction:
a nonzero operator with coefficients in 𝔽 has a largest degree. ∎

Checks (`first_order_checks.py` → `out_first_order_checks.txt`; Codex's independent ones in
`codex/independent_checks.py`):

1. the three primitives, symbolically (residual 0);
2. the residue: coefficient of 1/t of ½δQ/Q^{3/2} = −δ(a^{−1/2});
3. at a point of {L = 0}: the three shears have rank 3 and are tangent to the hyperplane;
4. exact linear algebra at random rational q, intersected over 3 points: among all polynomials
   in (a, b, c, π) of momentum degree ≤ 5, modulo the shell, the solvable ones are the
   constants only, for helium and for (Z₁, λ), at E = −2.9 and at E = 0 (table in §4). This
   is a finite check of B2, not a substitute for the argument.

## 4. Controls: where symmetries exist the criterion passes

The same test with fewer terms (B1 then only demands commuting with the corresponding
leading coefficients; candidates are polynomials in a, b, c, ℓ, π). Number of first-order
survivors of momentum degree n, against the true number of symmetries of order n from §6:

| case | first-order survivors, n = 1…5 (6) | true (§6), n = 1…6 |
|---|---|---|
| Z₁ only | 0, 2, 1, 4, 3 (7) | 0, 2, 1, 4, 2, 7 |
| Z₁, Z₂ | 0, 2, 1, 4, 3 | 0, 2, 0, 4, 1, 6 |
| Z₁, λ | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0, – |
| helium (also with w3-odd candidates) | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0, 0 |

* Z₁ only: a − b ≙ h₁ − h₂, ℓ² ≙ L₁², ℓπ ≙ p₂·A₁ (the third-order symmetry found in
  `../r4/third_order`; here s¹ = Z(q1·p2)/r1 is its known lower-order term), then products.
  First-order count = true count through order 4 and at order 6; one more at order 5.
* Z₁, Z₂: the first-order test is necessary, not sufficient (ℓπ survives to first order but
  is not a symmetry; the true fifth-order one is (A₁×A₂)·L, the fourth-order ones include
  A₁·A₂). The inequality true ≤ first-order holds everywhere, as it must.
* p1·p2 alone fails for a single nucleus through the pole (q1∧p2)/ℓ: its "integral" is
  rational, not polynomial, in the momenta.

(The survivors at E ≠ 0 are counted modulo the shell; degree 0 is the constant.)

## 5. The semiclassical route and Morales–Ramis (complement; partly cited, not fully proved)

What was asked first, and why it is not the proof:

1. **E ≠ 0 has no semiclassical limit at fixed energy.** Under w → sw the equation at (ħ, E)
   goes to (ħ s^{−1/4}, E s^{1/2}): large |w| at fixed E is ħ → 0 *and* energy → ∞, i.e. free
   motion. (That is the limit used above.) A genuine classical integral on all energy
   surfaces follows only for a family S_E polynomial in E, or an operator commuting with the
   Hamiltonian.
2. **E = 0 gives an integral on the zero-energy surface only**, equivalently a Killing tensor
   of the Jacobi metric |U||dw|², a cone metric. Along the homothetic (Wannier) orbit at zero
   energy the variational equation is of Euler type, x²y″ ∝ y: its Galois group is a torus for
   every λ. Morales–Ramis at first order says nothing there. The Yoshida/Kowalevski-exponent
   conditions only give resonance relations, which are satisfiable because the exponents come
   in pairs with rational sum.
3. **One extra integral is not Liouville integrability.** The theorem of Morales–Ramis needs
   a complete commuting set; a single symmetry operator gives one integral. The usable tool
   is Ziglin's lemma (k independent meromorphic integrals ⇒ k independent rational invariants
   of the Galois group).

What the route does give (`wannier_mr.py` → `out_wannier_mr.txt`):

* The only real Darboux point is the Wannier configuration r⃗1 = −r⃗2 (no collinear Z-e-e and
  no non-collinear central configuration exists for an infinitely heavy nucleus; elementary
  force balance). With V′(c) = c: the Hessian eigenvalues in ℝ⁶ are −2 (radial), 1, 1
  (rotations), and

      λ_W = −8Z/(4Z − 1)  (collinear asymmetric stretch),   λ_b = 4Z/(4Z − 1)  (bending, twice)
      9 − 8λ_W = (100Z − 9)/(4Z − 1),                       9 − 8λ_b = (4Z − 9)/(4Z − 1).

  Z = 2: λ_W = −16/7, λ_b = 8/7; 9 − 8λ = 191/7 and −1/7. Verified to 40 digits from the
  reduced potential on the shape sphere (λ = 1 − 4v″/v), Z = 1, 2, 3, 5/12, 10⁶.
* For k = −1 the Morales–Ramis list is λ ∈ {1, 0, −2, −5, −9, …} = {p(3 − p)/2}, i.e.
  9 − 8λ an odd square (table as quoted in Maciejewski–Przybylska–Yoshida, Thm 1.1; both
  general-k families give this set at k = −1; it is also the reducibility condition of the
  Gauss equation with exponent differences (1, ½, ½√(9 − 8λ))). λ_W is in the list only for
  Z = ¼ + 1/((m+3)(m−2)) ≤ 5/12; λ_b never for Z > ¼. Z → ∞ gives (−2, 1): two Kepler
  problems, in the list (control). Numerically: tr[M₀, M₁] − 2 ≠ 0 for the helium values and
  = 0 for the listed ones (output file).
* Reduction to L = 0. The normal variational equation of the reduced system
  H = 2|w||p|² + V(w) along the Wannier ray is y″ = −λμρ⁻³y for the two shape directions with
  the λ's above (full nonlinear integration against the linear equation: relative
  difference ≤ 1e-35, both directions, two times).
* Consequence (**argument, not a complete proof**; the Galois statements are cited, the
  non-equivalence of the two blocks is argued from exponents only, and the reduction at the
  rotationally singular collinear configuration is checked numerically, not proved; §9):
  outside the list each block has identity component SL(2, ℂ) (MPY Prop. 4.1: solvable iff
  listed; a non-solvable connected subgroup of SL(2) is SL(2)). The two blocks are not
  equivalent because the eigenvalue ratios at z = ∞, e^{iπ√(9−8λ)}, do not agree in any
  power: for ¼ < Z < 9/4 one is real-exponent and one is not; in general unless
  √((100Z − 9)(4Z − 9)) ∈ ℚ(…) (Z = 3: √873 irrational). So the normal group contains
  SL(2) × SL(2), which has no rational invariant, and the tangential block (λ = −2) has
  only dH. By Ziglin's lemma (MPY Lemma 2.1) zero-angular-momentum helium (Z > 5/12, the
  exceptional Z aside) has **no first integral independent of H that is meromorphic in a
  neighbourhood of the complexified Wannier orbit** at energy ≠ 0, if those steps hold. Via step-A-type reasoning
  this excludes E-polynomial families of symmetries with coefficients meromorphic near the
  Wannier ray. It is weaker than the theorem above in what it says about a fixed E and
  stronger in the class (meromorphic rather than in 𝔽).
* The classical corollary of §2–§3, by the same proof without the Galois-parity step being
  needed for quantum terms: classical L = 0 helium has no first integral polynomial in the
  momenta with coefficients in 𝔽 on any single energy surface, including E = 0.

## 6. Exact computation for orders ≤ 6 (`brute_force.py`, `modrank.c`, `ckt_degree_bound.py`)

No structure assumed. S = Σ_{α₁ ≤ 1, |α| ≤ n} a_α(x)∂^α in the flat form H = Δ₃ − Ũ; the a_α
are unknown power series at a rational (Heronian) base point x⁰; the equations are Taylor
coefficients of the reduced form of HS; rank modulo a prime by column-ordered elimination.

**Injectivity lemma (proved for n ≤ 6; this replaces the earlier "plateau + finite type").**
Let n ≤ 6. A reduced symmetry of order ≤ n, analytic near x⁰, all of whose coefficients a_α vanish at x⁰ to degree
2|α| (inclusive), is zero.
*Proof.* The order-(n+1) part of HS = RH says ξ·∇σ_n ≡ 0 mod |ξ|² for the top symbol σ_n: its
class mod |ξ|² is a conformal Killing tensor of flat ℝ³ (rank n). Reduced polynomials (degree
≤ 1 in ξ₁) are a complement of the ideal (|ξ|²), so σ_n is the reduced representative of that
tensor and jets correspond. Rank-n conformal Killing tensors are polynomials of degree ≤ 2n:
the equation has constant coefficients and is homogeneous, so homogeneous components and
x-derivatives of (formal) solutions are solutions, and it suffices that there is no solution
homogeneous of degree 2n + 1; `ckt_degree_bound.py` shows this by exact rank over ℚ for
n = 1…6 (solution counts per degree sum to C(2n+3, 3) = 10, 35, 84, 165, 286, 455, and are 0
in degree 2n + 1). This agrees with the known description of these tensors (Eastwood 2005,
recalled). So a vanishing 2n-jet forces σ_n = 0; S then has order ≤ n − 1 and is still a
reduced symmetry; descend. ∎
The bound is weighted (degree 2k for the coefficients of order k), slightly sharper than the
uniform 2n-jet suggested in the review.

**Certificate.** With the option `weighted` the unknowns are ordered by θ = degree − 2|α|.
Split the columns into high (θ > 0) and low (θ ≤ 0, l of them): M = [M_hi | M_lo]. Over a
field K the space of low jets that extend to a solution of the kept equations has dimension

    J_K = l − rank_K(M) + rank_K(M_hi),

and by the lemma J_ℚ bounds the dimension of the space of reduced symmetries of order ≤ n
analytic near x⁰ (truncation only removes equations). `brute_force.py` computes J_p, printed
as J_w(0). As Codex pointed out (`codex/REVIEW_2.md` §3; 1×3 counterexample [p | 1 0]),
**J_p does not bound J_ℚ by itself**: rank_p(M) ≤ rank_ℚ(M) helps, rank_p(M_hi) ≤ rank_ℚ(M_hi)
goes the wrong way. I agree; the first two versions of this section were wrong on this point.
The missing upper bound on rank_ℚ(M_hi) is supplied by `hi_kernel_certificate.py`:

* *Structural fact* (asserted term by term from the operator templates, exact): with
  `slope=1` (a_α truncated at D_k = D − (n − |α|), every equation that would need a missing
  unknown dropped) the columns of the two top degree layers, a_α y^m with |m| = D_k or
  D_k − 1, receive contributions only from the kinetic terms; every term containing the
  potential lands in a dropped equation. So these columns are the same small-integer columns
  for every potential, every coupling and every base point. (Cross-checked entry by entry
  against the matrix actually built for helium, n = 2, 3, 4.)
* For this integer matrix (split by layer and by parity under the three reflections) a kernel
  basis is computed modulo three 62-bit primes, lifted by CRT and rational reconstruction, and
  **verified exactly in integer arithmetic**; the vectors are in echelon form, hence
  independent over ℚ. Result: N = 161, 340, 615, 1006, 1533 exact high-only kernel vectors
  for n = 2, …, 6 (all in the top layer), so rank_ℚ(M_hi) ≤ #hi − N.
* N equals the modular nullity of M_hi in every run (J_w(max) − J_w(0) in the outputs; for
  helium 616 − 1, 1007 − 1, 1534 − 1 at n = 4, 5, 6). Therefore

      J_ℚ ≤ l − rank_p(M) + (#hi − N) = J_p = J_w(0).

So J_w(0) **is** a valid characteristic-zero upper bound, for every row of the table, and the
bound on rank(M_hi) is uniform in the potential and the base point. (D = 2n + 5.)

| couplings | n ≤ 2 | ≤ 3 | ≤ 4 | ≤ 5 | ≤ 6 |
|---|---|---|---|---|---|
| kinetic only | 26 | 70 | 155 | 301 | – |
| E | 8 | 16 | 36 | 63 | – |
| Z₁ or λ, with or without E | 3 | 4 | 8 | 10 | 17 |
| Z₁, Z₂, with or without E | 3 | 3 | 7 | 8 | 14 |
| Z₁, λ (± E); helium at E₀ and E = 0; generic; H⁻ | **1** | **1** | **1** | **1** | **1** |

Entries are J_w(0) (`out_cert_n*_D*.txt`; D = 9, 11, 13, 15, 17; p = 2147483629, for n = 6
p = 65521). They are upper bounds over ℚ for the number of symmetries of order ≤ n, constants
included. In the bottom row the bound 1 is attained by the constant. In the other rows
attainment is not shown here (explicit operators exist for n ≤ 3 in `../r4/third_order`), so
the "new per order" numbers below are differences of upper bounds, exact only where both
bounds are attained. New per order: kinetic 6, 19, 44, 85, 146; E: 1, 6, 8,
20, 27; one term: 0, 2, 1, 4, 2, 7; one axis: 0, 2, 0, 4, 1, 6. n = 6 was run for Z₁,
(Z₁, Z₂), (Z₁, λ) at E = 0, helium at E = 0 and E₀, H⁻; n = 4 additionally at two other base points
and n = 5 at one other (helium, Z₁). The J_w(0) values equal the plateau values of the first
round (`out_brute_*.txt`, uniform truncation, kept for reference).

What this proves, and what it does not:

* For each coupling set of the **bottom row** that was run (list above) and n ≤ 6: every
  symmetry of order ≤ n with coefficients analytic in a neighbourhood of x⁰ is AH + const.
  Certified: modular rank of M (a lower bound for rank_ℚ(M)), exact kernel vectors for M_hi,
  and the injectivity lemma. The control rows have nontrivial symmetries; for them the table
  gives upper bounds.
* Other base points / "any open set": for every base point x and every coupling,
  J_ℚ(x) ≤ l − rank(M(x)) + #hi − N with the same N, because the certified kernel vectors do
  not depend on x or the potential. rank(M(x)) is a single rank of a matrix whose entries are
  analytic in x on the connected domain {x₃ > 0} minus the Coulomb rays, so it is ≥ its value
  at x⁰ off a proper analytic subset. Hence J_ℚ(x) ≤ 1 for generic x, and a symmetry analytic
  on an open set Ω is trivial near a generic point of Ω, hence on its connected component.
  (The earlier version applied semicontinuity to the projected dimension itself, which is
  not a single rank; Codex's parameter version of the counterexample shows that was invalid.)
* Couplings: the same inequality with rank(M) polynomial in the couplings gives the statement
  on a nonempty Zariski-open set of (Z₁, Z₂, λ, E) containing the computed specialisations.
  It does not give every complex coupling with Z₁λ ≠ 0. Helium (E₀ entered as the decimal
  −2.903724377034120, and E = 0) and H⁻ are computed specialisations. The all-orders theorem
  covers all couplings, but only in 𝔽.
* Too small a D gives no certificate (n = 3, D = 11, slope 2: J_w(0) = 5).
* The first-round files `out_brute_*` (uniform truncation, plateau) are evidence only: neither
  the jet-injectivity nor the high-rank certificate applies to them as computed.

## 7. Literature (opened)

* A. J. Maciejewski, M. Przybylska, H. Yoshida, "Necessary conditions for partial and
  super-integrability of Hamiltonian systems with homogeneous potential", arXiv:nlin/0701057
  (read via ar5iv): Thm 1.1 (the Morales–Ramis list, quoted in §5), Lemma 2.1 (Ziglin-type
  lemma for Galois groups), Prop. 4.1 and Cor. 4.2 (solvable iff listed, then abelian),
  Thm 1.2 (l commuting integrals ⇒ l listed eigenvalues). Thm 1.2 is for flat kinetic energy
  on the full phase space; an integral that exists only on L = 0 is not covered, which is why
  §5 argues on the reduced system directly.
* M. Przybylska, A. J. Maciejewski, "Non-integrability of charged three-body problem",
  arXiv:2504.17302 (Celest. Mech. Dyn. Astron. 2025; first pages read): planar charged
  three-body problem with positive finite masses is not Liouville integrable with first
  integrals meromorphic in (r, p, |r_i − r_j|) unless two of the three couplings vanish. Same
  conclusion pattern as here (two couplings suffice); it concerns complete integrability, all
  angular momenta, finite masses. It does not contain the fixed-energy, single-integral,
  quantum statement. Helium is not mentioned.
* M. Eastwood, "Higher symmetries of the Laplacian", arXiv:hep-th/0206233 (Ann. Math. 161
  (2005)): abstract page only. It identifies the symmetry algebra of the flat Laplacian with a
  quotient of the enveloping algebra of the conformal algebra; the degree bound used in §6 is
  not quoted from it but computed (`ckt_degree_bound.py`).
* Search-result summaries only (not opened): Tsygvintsev (parabolic Lagrange orbits),
  Combot 2013 (algebraic potentials), Yagasaki (restricted problem), Llibre (helium periodic
  orbits). Recalled, not opened: Morales-Ruiz & Ramis 2001, Ziglin 1982, Kimura 1969,
  Yoshida 1987, Poincaré's first-order non-existence method.
* I found no statement of the theorem of this directory (two searches; no claim beyond that).

## 8. Gaps, failures, caveats

* **Class.** The proof uses that coefficients are single valued on complex lines up to the
  sign changes of r1, r2, r12, w3, ρ, and have expansions at infinity. Coefficients with
  ln ρ, non-half-integer powers, or other monodromy are not covered beyond order 6. With
  logarithms the first transport equation *can* be integrated (Codex's example: at T = 0 the
  dilation integral has m = 2 and s¹ = −Z a^{−1/2} log(q1·p1 + √a r1)); that primitive is not
  polynomial in the momenta, so it is not a differential symmetry, but it shows that B1 is
  not available outside 𝔽. Non-existence outside 𝔽 at order ≥ 7 is open.
* **Rigor.** §1–§3 are a written proof, reviewed once (§9), not formalised.
* **Finite nuclear mass / other mass ratios**: not treated. The proof uses only that the
  free orbits are straight lines and each potential term is 1/|linear form|, so it should go
  through in mass-scaled Jacobi coordinates; not checked.
* **§5** is not a complete proof (see there and §9).
* **§6**: one prime for the full-matrix rank (a second prime for n = 4, 5 in Codex's rerun);
  one base point for n = 6, two for n = 5, three for n = 4; sampled couplings only. The
  certificate rests on `ckt_degree_bound.py` and `hi_kernel_certificate.py` (both exact) and on
  the correctness of the matrix builder and `modrank.c`, which Codex inspected and re-ran
  (n = 2, 3; weighted runs n = 4, 5 and helium n = 6). The control rows are upper bounds, not
  exact counts. `hi_kernel_certificate.py` has not been reviewed.
* Tried and dropped: Morales–Ramis at zero energy (Euler equation, no obstruction); a direct
  ℝ⁴ null-line version of route 3 (equivalent to §3 at E = 0 but E enters as a fourth charge
  and the 19 + 44 + … conformal candidates must be carried; the ℝ⁶ form removes both).
* Nonclassical symmetries and non-differential (integral) operators: not addressed.

## 9. Review

Codex reviewed the first version (`codex/REVIEW.md`, with its own notes written beforehand in
`codex/INDEPENDENT.md` and independent checks in `codex/independent_checks.py`). Verdict:
**co-sign with stated corrections** for the fixed-energy theorem in 𝔽; no counterexample
found; not co-signed: the Morales–Ramis corollary, the order ≤ 6 analytic-coefficient claim as
then justified, and "all complex couplings" from sampled ranks.

I rechecked each repair before adopting it. What changed:

| review item | change here | my check |
|---|---|---|
| §1 symbol convention, quotient, reduced characters | §1 states the convention (symbol of a∂^α is a(iξ)^α) and that all brackets are on the rotational quotient; §2 states that each character component of s⁰ is reduced, hence zero if it vanishes on the shell | the displayed graded equations of the first version were already consistent with this convention (rederived); the convention was unstated, which I agree was a defect |
| §2 "logarithms cannot cancel" | replaced by τ = (YB₁ − (B₁/a)Ya)/a, rational, and the residue at infinity of (Z/2)P/Q^{3/2} on z² = Q | Dτ = m, DP, D²P = 2Ya rederived; I write τ with B₁/a in place of t, which makes it a function on phase space |
| §3 polynomiality of f | rational descent by the three shears spanning the hyperplane L(·, p) = 0; no polar divisor; normality of the quadric cone for E = 0; dimension count corrected (7, 6, 5; 3, 2) | shear tangency and rank now tested at a point of {L = 0} in `first_order_checks.py` (the old test was at a point off L = 0); I phrase the pole argument through the identity B·s⁰ = A at (q⁰, p⁰) |
| §4 "fill the shell", uniqueness | the two explicit incidence families (q1 = αp1, q2 = βp2; q = tv, q2∧P = −tπ) and the uniqueness of the primitive in the odd character | both families checked to satisfy L = 0 and to reach generic q, so coefficient denominators are avoided |
| §5 closing argument | largest homogeneous degree, no induction on differential order | agreed |
| §5 coefficient field | the theorem is stated for H as displayed; transfer only to fH with f ∈ 𝔽 and to conjugates with logarithmic derivatives in 𝔽 | agreed |
| §7 order 4–6 not certified | injectivity lemma proved (weighted 2\|α\|-jets; degree bound for conformal Killing tensors by exact rank, n ≤ 6); all orders rerun with J_w(0) reported; coupling and continuation caveats stated | new runs `out_cert_*`; see §6 |
| E = 0 details | ρ²(t) is linear at E = 0; null total momentum with a ≠ 0 | agreed |

Disagreements: none of substance. Two remarks. (i) The review calls the factors of i in the
first version a mixture of conventions; they follow from one convention, which was not
written down. (ii) For §7 the review proposes the uniform 2n-jet with a citation; I use the
weighted bound and prove the degree bound by computation instead of citing it, because I
could not open a source that states it in the form needed.

Not rerun in this revision: `first_order_checks.py` at degree 6 (degree 5 was rerun after the
change to item 3); `wannier_mr.py` (unchanged); the first-round `out_brute_*` files (kept).
Codex did not rerun the order 4–6 ranks, and has not seen the new §6.

**Second pass** (`codex/REVIEW_2.md`, `codex/review2_checks.py`). Verdict: the theorem in 𝔽
is co-signed once a sign in §3 is fixed; the order ≤ 6 certificate had a genuine logical gap.
Both points checked and accepted:

| second-review item | change here |
|---|---|
| §3: s¹₁ must be replaced by s¹₁ − kV₁ (not +); "τ = 0" should be "τ = 0 may be chosen" | rederived (s⁰ = f + k(T − E) gives m = Dk and the right side X_fV₁ + D(kV₁)); fixed. The error was mine and local; B2 is unaffected |
| §6: J_p = l − rank_p(M) + rank_p(M_hi) does not bound J_ℚ | correct, and it also invalidated the semicontinuity paragraph. Repaired by `hi_kernel_certificate.py`: the top-layer columns are potential-independent integer columns (asserted from the templates, cross-checked on the helium matrix for n ≤ 4), and N = 161, 340, 615, 1006, 1533 kernel vectors are verified exactly, equal to the modular high nullities for n = 2…6. This is the first repair Codex listed (exhibit the rational high-only kernel vectors), made uniform in the potential, which also repairs continuation and genericity |
| §6 wording | "every symmetry is AH + const" restricted to the bottom-row couplings; control rows called upper bounds; "n ≤ 6" added to the lemma |

No disagreement with the second review. Codex has not seen `hi_kernel_certificate.py` or this
version of §6; until it does, "certified" in §6 is my claim, not a co-signed one. Not rerun in
this revision: the `out_cert_*` matrices (unchanged; the certificate needs only their printed
ranks), `first_order_checks.py`, `wannier_mr.py`.

Still unproved after the review: (1) coefficients outside 𝔽 at order ≥ 7; (2) the
Morales–Ramis corollary of §5: that the two normal blocks have joint identity component
SL(2) × SL(2) (non-equivalence), and that Ziglin's lemma applies to the reduced system at the
collinear configuration, need an actual differential-Galois/reduction proof; (3) the
analytic-coefficient statement for every complex coupling rather than a Zariski-open set and
the computed specialisations; (4) other mass ratios.

## Files

| file | content |
|---|---|
| `first_order_checks.py [maxdeg]` → `out_first_order_checks.txt` (maxdeg 5; 6 takes over half an hour and was stopped after its first line) | §3 formulas, shears, first-order survivors by degree (helium and controls) |
| `ckt_degree_bound.py` → `out_ckt_degree_bound.txt` | §6: conformal Killing tensors of rank ≤ 6 have degree ≤ 2n (exact) |
| `hi_kernel_certificate.py [nmax]` → `out_hi_kernel_certificate.txt` | §6: exact rational kernel vectors of the high-jet block, potential-independent; cross-check against the helium matrix (needs `./modrank`) |
| `brute_force.py n D [pt=i] [case=j …] [weighted] [slope=s]`, `modrank.c` → `out_cert_n*_D*.txt` (certified, `weighted slope=1`), `out_brute_n*_D*.txt` (first round) | §6. Build: `cc -O3 -o modrank modrank.c; cc -O3 -DELT=uint16_t -o modrank16 modrank.c`; `SAO_P=65521` selects the 16-bit prime; `SAO_TMP` = scratch directory (matrix files up to 6 GB) |
| `wannier_mr.py` → `out_wannier_mr.txt` | §5: λ's, reduced variational equation, monodromy traces |
| `codex/` | Codex's review, independent notes and checks (not edited here) |

Python: venv with sympy, mpmath, numpy, python-flint (`~/.venvs/sao`). No PSLQ was used.
