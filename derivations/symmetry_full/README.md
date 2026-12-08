# Symmetry operators of the full two-electron operator on ℝ⁶ (all L, not only S states)

    H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E      on ℝ⁶ ∋ x = (q1, q2) = (r⃗1, r⃗2),   V := −Z₁/r1 − Z₂/r2 + λ/r12

**Verdict.** Nothing new appears when the restriction to S states is dropped. For Z₁λ ≠ 0 the only differential
operators S with HS = RH are, modulo AH, the polynomials in the total angular momentum L⃗ = q1×p1 + q2×p2
(Theorem 1). There is no operator taking S states to P or D states, or any fixed-L sector to another one, other than
these: restricted to a fixed-(L, parity) sector, every symmetry acts as a polynomial in L⃗ (Theorem 2); in
particular every intertwiner from the S-wave equation to the reduced P-wave, D-wave, … equations is zero modulo H.
Parity and (Z₁ = Z₂) exchange are symmetries but not differential operators; parity reappears in Theorem 2 only as
"the two parity blocks of a fixed L get independent polynomials".

Notation: p = −i∇; L̂ the operator, L(q, p) = q1×p1 + q2×p2 its symbol; ρ² = r1² + r2²; w3 = 2|q1×q2|;
𝔽₆ := ℂ(q1, q2)(r1, r2, r12, ρ, w3) (rational functions of the six Cartesian coordinates with five radicals
adjoined; it contains the field 𝔽 of `../symmetry_all_orders`, cited as [AO]). S is a *symmetry* if HS = RH for some
differential operator R.

**Theorem 1 (ℝ⁶).** Let Z₁ ≠ 0 and λ ≠ 0 (Z₂, E ∈ ℂ arbitrary). Let S be a differential operator on ℝ⁶ of any
finite order with coefficients in 𝔽₆. If HS = RH, then S = AH + P(L̂) with A over 𝔽₆ and P a polynomial in
L̂₁, L̂₂, L̂₃, unique as an element of U(so(3)). So {symmetries}/{AH} ≅ U(so(3)); of order ≤ n: 1, 4, 10, 20, …

**Theorem 2 (fixed L).** Same couplings. Fix an integer j ≥ 0 and a parity (even if j = 0), and let 𝒮 = {Σᵢ Yᵢ(q) φᵢ(r1, r2, r12)} be that
sector (Yᵢ: polynomial covariants, e.g. S: 1; P°: q1, q2; Pᵉ: q1×q2; one fixed Cartesian or m component). Let S be a
differential operator on ℝ⁶ with coefficients in 𝔽₆ such that HSψ = RHψ for all ψ ∈ 𝒮 (R any differential
operator). Then Sψ = (AH + P(L̂))ψ on 𝒮. In particular, for the reduced operators H_𝒮 (H(Yφ) = Y·H_𝒮φ):

* every intertwiner D (matrix of differential operators in (r1, r2, r12) over 𝔽 with H_𝒮′ D = R H_𝒮) between two
  different sectors 𝒮 ≠ 𝒮′ — S → P°, S → Pᵉ, S → D, P° ↔ Pᵉ, … — is D = A H_𝒮;
* for 𝒮′ = 𝒮: D = A H_𝒮 + κ·1, κ ∈ ℂ.

For j = 0 this contains the 𝔽-theorem of [AO] and adds: no operator maps S states to *anything* but S states.

Proofs: §2 (Theorem 1), §3 (Theorem 2); both rerun Steps A/B of [AO]. Exact computations that assume no structure:
§5. With one coupling off the known larger algebras appear (§4, §5).

## 1. Setting on T*ℝ⁶

* **Characters.** 𝔽₆ is Galois over ℂ(q) with group (ℤ₂)⁵ (sign changes of r1, r2, r12, ρ, w3); −Z₁/r1 is odd under
  the first only, etc. Operators and symbols split into 32 character components.
* **Grading.** deg(a(q)∂^α) := homogeneity degree of a. Elements of 𝔽₆ are not finite sums of homogeneous ones:
  a(sq) has a Laurent expansion in s⁻¹ with homogeneous coefficients in 𝔽₆ of integer degree (r1, r2, r12, ρ: 1;
  w3: 2) and a largest degree; deg is a valuation, and HS = RH is compared degree by degree. The characters act on
  coefficients only (Cartesian p). H = (−½Δ − E) [degree 0, constant coefficients] + V [−1].
* **Symbols.** a(q)∂^α ↦ a(q)(ip)^α; A∘B = Σ_γ ((−i)^{|γ|}/γ!) ∂_p^γA ∂_q^γB. T = ½(p1² + p2²).
  {A, B} := ∂_pA·∂_qB − ∂_qA·∂_pB, X_A := {A, ·}; D := X_T = p·∂_q (free flow q + tp).
* **Reduced form.** S = AH + S_red uniquely with S_red of degree ≤ 1 in ∂/∂x₁. Reduction does not raise the degree,
  and the top-degree symbol of S_red is the remainder of the top-degree symbol of S modulo T − E (if that remainder
  is zero, the degree drops).
* a = p1², b = p2², c = p1·p2, π = p1×p2, v = p1 − p2, ℓ1 = q1×p1, B₁ = q1·p1, Q₁ = r1²; M_E := {p ∈ ℂ⁶ : T = E}
  (smooth quadric, or the nondegenerate cone if E = 0; irreducible, homogeneous under SO(6, ℂ) away from p = 0).

## 2. Proof of Theorem 1

**Step A (as [AO §2], simpler: Cartesian coordinates).** S ≠ 0 reduced symmetry, d its top degree, s⁰, s¹ the
symbols of its parts of degree d, d − 1 (ρ⁰, ρ¹ for R). The graded parts of HS = RH are

    d:      ρ⁰ = s⁰
    d − 1:  D s⁰ = m (T − E),            m := i(ρ¹ − s¹)
    d − 2:  D s¹ ≡ {s⁰, V} + mV + (i/2)Δ_q s⁰     mod (T − E).

On a generic free orbit in ℂ⁶ the polynomials r1², r2², r12², ρ² (degree 2 in t; ρ² of degree 1 if E = 0) and
|q1×q2|² (degree 4) have simple, pairwise distinct roots (`checks.py`), so a character component of s⁰ with
nontrivial character, constant on shell orbits, has a square of odd valuation somewhere: it vanishes on the shell,
hence is zero (reduced). So s⁰, m ∈ ℂ(q)[p]. Let χ₁ be the character odd in r1 and even in r2, r12, ρ, w3, and s¹₁
the χ₁-component of s¹ (r1 × an element of ℂ(q)[p]); likewise χ₁₂, s¹₁₂. The χ₁ (resp. χ₁₂) part of the degree d − 2
equation is

    (★)   D s¹₁ ≡ Y V₁ + m V₁   mod (T − E),     Y := X_{s⁰},   V₁ = −Z₁/r1      (same with V₁₂ = λ/r12).

**B1 (residues; [AO §3] verbatim, with 3-vectors).** [D, Y] = mD on the shell; τ := (YB₁ − (B₁/a)Ya)/a has Dτ = m;
P := YQ₁ − τDQ₁ has D²P = 2Ya, D³P = 0; D(s¹₁ − τV₁) = (Z₁/2)P/Q₁^{3/2}. On a generic shell line s¹₁ − τV₁ is
√Q₁ × (rational in t), so the residues ±(Z₁/2)Ya/a^{3/2} at infinity vanish: Ya = 0. Likewise Y|v|² = 0 (λ ≠ 0), and
YT = 0 on the shell. Hence **Ya = Yb = Yc = 0 on the shell**: s⁰ is invariant under the three shears
q ↦ q + t(2p1, 0), q + t(0, 2p2), q + t(p2, p1).

**The new point: the shears span 3 of the 6 q-directions.** For π ≠ 0 the functions invariant under them are the
functions of p and of L (L·p1 = −q2·π, L·p2 = q1·π, L·π linear in q; all three shear-invariant). So

    s⁰ ≡ f(p, L)   mod (T − E),     f rational on M_E × ℂ³_L.

(Explicitly f(p, L) := s⁰(σ(p, L), p) for a section σ of q ↦ L(q, p), linear in L and rational in p; the kernel of
that map is the span of the shears.) Extend f rationally off M_E; k := (s⁰ − f)/(T − E) is rational in p, regular
wherever s⁰ and f are, and another extension changes u by g·p1, ω by g·v and the solution below by gV₁, gV₁₂:
neither p1×u nor v×ω changes. Df = 0, so with s⁰ = f + k(T − E): D(s¹₁ − kV₁) ≡ {f, V₁} = Z₁ (q1·u)/r1³, u := (∂f/∂p1)(p, L) at fixed L (the
derivative through L drops out: rotations preserve r1), and u is constant on orbits. The solution in the character
χ₁ is unique (the difference of two is r1 × a function rational along orbits and constant on them: zero), and it is

    s¹₁ − kV₁ = −Z₁ (q1×u)·ℓ1 / (|ℓ1|² r1);     pair:  s¹₁₂ − kV₁₂ = λ (q×ω)·(q×v) / (|q×v|² r12),
    q := q1 − q2,  ω := ∂f/∂p1 − ∂f/∂p2.

**B2 (poles on the null cones of ℓ1 and q×v).** On the shell, (q1×u)·ℓ1/|ℓ1|² = −r1(s¹₁ − kV₁)/Z₁, and the right
side is regular off {G(q) = 0} ∪ {B(p, L(q, p)) = 0} (G, B: denominators of s⁰, s¹ and of f). The divisor
Z := {ℓ1·ℓ1 = 0} of the shell is irreducible (ℓ1·ℓ1 = 0 iff p1 ∈ span(q1, n), n isotropic in q1^⊥: a plane bundle
over the conic of isotropic lines, then quadrics p2·p2 = 2E − α²Q₁), and it dominates q-space (p1 = αq1) and
(p, L)-space: under q ↦ q + γ(p2, p1), ℓ1 ↦ ℓ1 − γπ, and |ℓ1 − γπ|² is quadratic in γ with leading coefficient π·π
and discriminant −4a(L·p2)². So for a, π·π, L·p2 ≠ 0 (a dense open subset of M_E × ℂ³, cone included) the fibre
{q : L(q, p) = L} meets Z in two planes q⁰_± + (αp1, βp2), with ℓ1 = n_± two independent null vectors spanning the
nondegenerate plane p1^⊥; neither plane lies in {G = 0} for generic (p, L) (else {G = 0} ∩ Z would have the
dimension of Z), nor in {B = 0}. Hence (q1×u)·ℓ1 = 0 at generic points of both planes. The shear q1 ↦ q1 + αp1
preserves them, p, L, u and adds α(p1×u)·ℓ1: so (p1×u)·n_± = 0, and p1×u ∈ p1^⊥ gives p1×u = 0. The pair is the same
statement after the orthogonal change ((q1 − q2)/√2, (q1 + q2)/√2), which preserves T and L (conditions |v|² ≠ 0,
L·(p1 + p2) ≠ 0). Hence, on M_E × ℂ³,

    p1 × ∂f/∂p1 = 0,       v × (∂/∂p1 − ∂/∂p2) f = 0       (at fixed L):

f is invariant under the rotations of p1 at fixed p2 and under the rotations of v at fixed p1 + p2. Both preserve
p1² + p2², and together they generate so(6) (`checks.py`: the generated Lie algebra has dimension 15), whose fields
span T_pM_E at every p ≠ 0, cone included; so d_pf = 0 on the irreducible M_E. So f = P(L): rational in L, hence a
polynomial (for generic fixed q the linear map
p ↦ L(q, p) has a polynomial section L ↦ p(L) ∈ M_E, and P(L) = s⁰(q, p(L)); Codex, `codex/REVIEW_2.md` §4.2),
homogeneous of degree d ≥ 0: in s⁰ − P(L) = k(T − E) split by homogeneity in q; a component P_j, j ≠ d, has
P_j(L) ∈ (T − E), so P_j = 0 because (p, L) maps the shell dominantly onto M_E × ℂ³.

**Induction.** The top-degree symbol of P(L̂) (any ordering) is P(L). So red(S − P(L̂)) is a reduced symmetry of top
degree < d; degrees are integers and those of nonzero reduced symmetries are ≥ 0; after at most d + 1 steps
S = AH + P(L̂). Uniqueness and faithfulness together: a nonzero x ∈ U(so(3)) of PBW degree n has degree-n symbol
P_n(L) ∉ (T − E), while the top symbol of AH is a⁰(T − E); so x̂ ∉ {AH}. (With the ordinary principal symbol:
the counts 1, 4, 10, 20 by order.) ∎

Only Z₁λ ≠ 0 was used: one nucleus gives the rotations of p1, the electron pair those of p1 − p2.

## 3. Proof of Theorem 2: the same on the constraint surface L = 0

An ℝ⁶ operator restricted to 𝒮 is a row (Sᵢ) of operators *along the quotient*, Sᵢ = Σ_α a_{iα}(q) ∂_r^α
(a ∈ 𝔽₆; they take functions of r = (r1, r2, r12) to functions on ℝ⁶), and conversely. The hypothesis reads
H Sᵢ = Σ_k R_k (H_𝒮)_{ki}, with H_𝒮 = H_S·1 + C, H_S the S-wave operator and C = c¹ + c⁰ of order 1 and 0.

* **Symbols** live on C := {(q, p) : L(q, p) = 0} ≅ {(q, ξ)}, p = Σ_j ξ_j ∇r_j (for q not collinear), polynomial in
  ξ. On C all motion is planar: q1, q2, p1, p2 ⊥ n̂ := 2 q1×q2/w3, and n̂ is constant along the free flow.
* **Calculus.** H(aψ) = a·Hψ − ∇a·∇ψ − ½(Δa)ψ gives, with h_S = T − E + V + T₁ the full symbol of H_S,
      sym(H∘S) = h_S·s − i p·∇_q|_ξ s − ½ Δ_q|_ξ s;      R∘H_𝒮: the usual composition in r.
  Applied to S = Y (multiplication): D Y = i Y c¹ and Y c⁰ = −½ΔY (= 0: the covariants are harmonic). D is the
  free flow on C, in the coordinates (q, ξ): D = p·∇_q|_ξ − ∂_rT·∂_ξ; the first part comes from H∘S, the second
  from R∘H_𝒮 (on Y only the first acts).
* **Characters** act on symbols at fixed Cartesian p (equivalently on the coefficients when the operator is written
  with ∂_x, ∂_y, ∂_z, x = r1², y = r2², z = q1·q2; in (r, ξ): r1 ↦ −r1 together with ξ₁ ↦ −ξ₁).
* **Frame.** Take Y_{μi}(q), μ, i = 1 … 2j + 1, all components μ and both parities i: an invertible matrix over
  ℂ(q) (the covariants span V_j on a free orbit). H_𝒮 is block diagonal in parity; for a fixed-parity sector put
  Sᵢ = Rᵢ = 0 on the other block. Write symbols as s = λY, λ = (λ_μ). Grading: degrees of sᵢ shifted
  by deg Yᵢ. Reduced: degree ≤ 1 in ξ₁.

**Steps A, B1 for λ.** The graded equations become ρ⁰ = s⁰; Dλ⁰ = ν(T − E); and, odd in r1,
D λ¹₁ ≡ ∂_ξλ⁰·∂_rV₁ + νV₁: the scalar problem (★) for each λ⁰_μ on C (the frame absorbs c¹: −iD(λY) − λYc¹ = −i(Dλ)Y; all other
terms have trivial or w3 character). Orbits in C are planar, where w3 is a polynomial in t: as in [AO], only the trivial and the w3
character survive in λ⁰. B1 (with any extension of λ⁰ off C; brackets with rotation invariants do not depend on it)
gives invariance under the three shears, which now span {q : L(q, p) = 0}: **λ⁰ ≡ f(p) on C ∩ shell**,
f = f₀(p) + (n̂·π) f₁(p) with f₀, f₁ rational on M_E (n̂·π = ±√(π·π), from w3), not assumed rotation invariant and
not a polynomial.

**B2 on C.** k := (λ⁰ − f)/(T − E) is only rational, with poles on hypersurfaces G(q) = 0 or B(p) = 0. On C, ℓ1 ∥ π,
the formula of §2 has a simple pole on the divisor ℓ1 = 0 of C ∩ shell, {q1 = αp1, q2 = βp2}, which lies in no
G(q) = 0 or B(p) = 0; regularity at its generic point gives only π·(p1 × ∂f/∂p1) = 0, and
π·(v × (∂/∂p1 − ∂/∂p2)f) = 0 from the pair: the rotations W₁ of p1 and W₂ of v *inside the plane* Π = span(p1, p2).
(Unlike [AO §3 B2], f is not rotation invariant.) On a slice {p1, p2 ∈ Π} ∩ M_E they generate
{S⊗J : S symmetric 2×2} ⊕ ℂ·(ε⊗1) ≅ gl(2) ([W₁, W₂] = ½ε⊗1), which in z_k = p_{kx} + ip_{ky}, z′_k = p_{kx} − ip_{ky}
is GL(2) acting by (g, g^{−T}) on {z·z′ = 2E}: transitive for E ≠ 0, a dense orbit for E = 0. So f is constant on
each slice: f₀ and (n̂·π)f₁ are functions of π up to scale; p ↦ p1×p2 has irreducible generic fibres on M_E, so
they are rational in π (f₁ = h(π), homogeneous of degree −1, (n̂·π)f₁ = h(n̂)). So f depends on the plane only:

    λ⁰_μ ≡ F_μ(n̂),    F_μ rational on the sphere n̂·n̂ = 1,   d = 0,   s⁰ᵢ = Ψᵢ(q) := Σ_μ F_μ(n̂(q)) Y_{μi}(q),  m = 0.

(Degree: F(n̂(q)) is homogeneous of degree 0 in q. Exactly: s⁰ − Ψ is reduced and divisible by T − E. B1 on C: use
any extension of λ⁰ off C; two extensions differ by Σ aᵢLᵢ, whose brackets with the rotation invariants T, a, b, c,
Q₁, B₁ used in B1 vanish on C.)
**This is where the full problem differs from L = 0:** the first-order problem (★) does not see functions of the
orientation of the triangle plane. For free motion they are genuine: n̂ = π/|π| on C, and π = p1×p2 commutes with −½Δ.

**The degree −2 equation.** With s⁰ = Ψ(q) free of ξ and ρ¹ = s¹, every other term of the degree −2 equation
vanishes identically (V, T₁, c¹ and the second-order composition term all multiply ∂_ξs⁰ or m); the potential does
not occur. So (3.1) below is a statement about the free operator, valid for any potential of degree −1. The
equation is, with κ := s¹Y⁻¹ (its part of trivial and w3 character; the other parts are flow invariants, zero),

    D κ_ν ≡ (i/2)[ΔF_ν + 2 Σ_μ ∇F_μ·(∇Y Y⁻¹)_{μν}] = (i/2) Σ_{a,b} (I⁻¹)_{ab}(q) h_{ab,ν}(n̂)     on C ∩ shell,
    h_{ab} := ½(ζ_aζ_b + ζ_bζ_a)F + (ζ_aF)𝒥_b + (ζ_bF)𝒥_a,

ζ_a the rotation vector fields, I = ρ²·1 − q1q1ᵀ − q2q2ᵀ the inertia tensor, 𝒥_a the constant matrices ζ_aY = 𝒥_aY.
(∇F is vertical, ∇F = Σ I⁻¹_{ab}(ζ_aF)Z_b with Z_b the rotation field as a vector; ΔF = Σ I⁻¹_{ab}ζ_aζ_bF.)
On planar configurations I⁻¹ = n̂n̂ᵀ/ρ² ⊕ M/N², with M = q1q1ᵀ + q2q2ᵀ (2×2, in the plane) and N = q1∧q2, and
h_{n̂n̂} = 0, so the right side is G₀/N², G₀ := (i/2) Σ_{a,b ⊥ n̂} M_{ab}(q) h_{ab}(n̂), a function of q alone. (The
residues of G₀/N² on orbits vanish identically on C, because D[−DM/(2πN)] = M/N² there: a *residue* test is empty —
found by `checks.py` and independently by Codex. The *double pole* is not.) Fix a generic plane. In planar
Cartesian momenta, ξ₁/r1 = −(p1∧d)/N, ξ₂/r2 = −(p2∧d)/N, ξ₃/r12 = −(q1∧p1)/N (d = q1 − q2): κ is a polynomial in p
whose coefficients have poles in q only, κ ∈ B[1/N], B := 𝒪[p]/(L, T − E), 𝒪 := ℂ[q] localized at the prime (N)
(collinear configurations). B is a domain (L has a unit coefficient; the quadric is irreducible over ℂ(q)), and so
is B/(N) (over generic, non-isotropic collinear q = (xe, ye), x² + y² ≠ 0, the shell fibre is the rank-3 quadric
u² + v² + (x² + y²)z² = 2E) in which DN = −(x² + y²)z is nonzero and not a unit. Write κ = b/N^k, b ∈ B, k minimal.
If G₀ ≢ 0 mod N, then Dκ = (N·Db − k b·DN)/N^{k+1} = G₀/N² forces k = 1 and b·DN ≡ −G₀ mod N: a non-unit times b
equal to a unit (G₀ mod N lies in the residue field of 𝒪). Contradiction; so G₀ = 0 at generic collinear q, where
G₀ = (i/2)(x² + y²) h(e, e): the quadratic form h vanishes on the plane (Codex's local-ring form of the argument,
`codex/REVIEW_3.md` §3). Hence

    h_{ab}(n̂) = 0   for all a, b ⊥ n̂, at every n̂.                                           (3.1)

**Solving (3.1).** Along a great circle n̂(θ) (rotation about a ⊥ n̂), h_{aa} = 0 reads k″ + 2k′𝒥_a = 0 for
k(θ) = F(n̂(θ)): F is determined by its 1-jet at a point, and the full system leaves, for each j, exactly the
solutions (`checks.py`: formal power-series solution space of (3.1) of dimension 1, 6, 10, 14 for j = 0 … 3, no
ansatz)

    F = c + c′·D^j(rotation by π about n̂),      c, c′ constant rows   (c′ absent for j = 0).

Why: on an orbit q = gq⁰ put Φ(g) := F(ge_z)D(g) (D the representation on the index μ, Λ_α the left-invariant
fields); (3.1) and the invariance of F(ge_z) under g ↦ g e^{θJ₃} say Λ₃Φ = Φ𝖩₃, {Λ_α, Λ_β}Φ = Φ{𝖩_α, 𝖩_β} for
α, β ∈ {1, 2} (ζ_aζ_b at g with a = ge_α, b = ge_β is Λ_αΛ_β, and 𝒥_{ge_α} = D(g)𝖩_αD(g)⁻¹). F is real-analytic on
S²: F(e^{w×}n̂₀) = F(n̂₀) + (ζ_wF)(n̂₀)·g(𝒥_w), g(x) = (1 − e^{−2x})/(2x) entire, is analytic in w for |w| < π, so the
rational F has no pole or indeterminacy off −n̂₀; a second base point covers −n̂₀. Summing the squares gives
(ΣΛ²)Φ = −j(j+1)Φ, so by Peter–Weyl Φ_ν(g) = Σ_{κ,τ} D_{κτ}(g)X^κ_{τν} with constant matrices X^κ (all j); the
D_{κτ} are independent and Λ_αD = D𝖩_α, so the system says that each X^κ commutes with 𝖩₃, 𝖩₁², 𝖩₂², {𝖩₁, 𝖩₂}, whose
commutant is spanned by 1 and D(R_z(π)) (in the weight basis: c_{m+2} = c_m): Φ = (c + c′D(R_{ge_z}(π)))D(g). For
F = D(R_n̂(π)): Ψᵢ = εᵢYᵢ, εᵢ = parity of Yᵢ. Hence

    s⁰ᵢ = Σ_μ (c_μ + εᵢ c′_μ) Y_{μi}:

on each parity block the symbol of a constant combination of the components Y_μ, i.e. of P(L̂)|_𝒮 (U(so(3)) acts
irreducibly on V_j). Subtracting it lowers the degree below 0; reduced symmetries have d = 0; so S = AH + P(L̂) on 𝒮.
Intertwiners: given H_𝒮′D = RH_𝒮, divide D = A′H_𝒮 + D_red over 𝔽; the row Sᵢ = Σ_l Y′_l D_red,li is reduced and
satisfies the hypothesis, so Σ_l Y′_l(q)D_red,li = Σ_μ c_μY_{μi}(q). Coefficient of ∂^α, α ≠ 0: Σ_l Y′_l d_l(r) = 0 for
every component of Y′ (rotate q), and the frame is invertible: d = 0. α = 0: the two sides lie in the (j′, parity′)
and the (j, parity) isotypic parts of the functions on ℝ⁶: both vanish if 𝒮′ ≠ 𝒮, and D_red = κ·1 if 𝒮′ = 𝒮. For E = 0 the step to (3.1) is one line (Codex): D raises the ξ-degree by one
and (T) starts in degree 2, so Dκ ≡ G₀/N² mod T forces G₀ = 0. ∎

## 4. Controls: what the method leaves when a coupling is switched off (necessary conditions only)

| couplings | B1 gives invariance under | s⁰ on the shell | known algebra (mod H, fixed E) |
|---|---|---|---|
| none | – | constants of free motion: p, q∧p | Killing tensors of ℝ⁶ (conformal ones too if E = 0) |
| Z₁ | shear of q1 | f(p, ℓ1, q2×p2, …) with the nuclear pole condition | L⃗1, Runge–Lenz A⃗1, h₁; p⃗2, L⃗2 |
| Z₁, Z₂ | shears of q1, q2 | f(p, ℓ1, ℓ2) with two pole conditions | L⃗1, A⃗1, L⃗2, A⃗2, h₁ − h₂ |
| λ | shear of q1 − q2 | f(p, q×v, centre of mass) | centre-of-mass p⃗, L⃗; relative L⃗, A⃗ |
| Z₁, λ | all three shears | P(L) | U(so(3)) |

The known generators pass the pole conditions and the test rejects p1, p1·p2, π, … (`checks.py` 7); it is necessary
only (e.g. every multiple of ℓ1·ℓ1 passes the first-order nuclear test). The formula for s¹₁ reproduces Runge–Lenz:
f = (p1×ℓ1)_k gives s¹₁ = −Z₁ q1_k/r1. With one electron free the one-electron energy is not fixed by E, so "so(4)"
is meant loosely. Counts: §5.

## 5. Exact computations assuming no structure

![symmetries per order](symmetry_full.png)

**First order, all couplings (symbolic; `first_order_r6.py`, Codex: `codex/first_order.py`).** S = ξ·∇ + c is a
symmetry iff ξ is a conformal Killing vector of ℝ⁶ (28 parameters), c = μ + const, and ξ·∇V + μ(V − E) = 0; since
1, r1, r2, r12 are independent over ℂ(x), each active Coulomb term gives one polynomial identity. Result, for every
value of the nonzero couplings: Z₁λ ≠ 0 ⇒ only L̂₁, L̂₂, L̂₃ and 1 (first row of the table). Proved.

**ℝ⁶, orders ≤ 3 (`brute_force_r6.py`, `ckt_degree_bound_r6.py`, `known_symmetries_r6.py`).** The method of
[AO §6] in six variables: unknown reduced S with power-series coefficients at a rational point with rational r1, r2,
r12; equations = Taylor coefficients of the reduced form of HS; exact ranks mod p. Conformal Killing tensors of ℝ⁶
of rank n ≤ 3 are polynomials of degree ≤ 2n (exact rank over ℚ: 28, 300, 1925 of them), so a reduced symmetry with
vanishing low jets is zero, and here the truncated matrix has no high-only kernel, so
#symmetries ≤ #columns − rank_p(M) is a bound over ℚ. Number of symmetries of order ≤ n modulo AH:

| couplings (E = 0 and E ≠ 0 alike unless stated) | n ≤ 1 | n ≤ 2 | n ≤ 3 | attained by |
|---|---|---|---|---|
| none, E = 0 | 29 | 329 | 2254 | conformal algebra so(7,1) |
| none, E ≠ 0 | 22 | 217 | 1372 | Euclidean algebra e(6) |
| Z₁ only; λ only | 10 | 57 | 239 | L⃗1, L⃗2, p⃗2, Runge–Lenz A⃗1 (resp. centre of mass and relative) |
| Z₁, Z₂ | 7 | 35 | 131 | L⃗1, L⃗2, A⃗1, A⃗2, h₁ |
| Z₁, λ; generic Z₁, Z₂, λ; helium at E₀ and at E = 0 | **4** | **10** | **20** | polynomials in L⃗ |

Every entry is an upper bound equal to the number of independent known operators, i.e. exact for the sampled
couplings and for operators analytic near the base point (two base points, p = 65521 and 65519; largest system
422577 × 321530, n = 3, D = 9). No extra operator at any order; every control equals its known algebra.

**Sector intertwiners (`sector_operators.py`, `intertwiners.py`; independently Codex, `codex/INDEPENDENT_1.md`).**
Reduced operators in (x, y, z) = (r1², r2², q1·q2), verified against Δ₆ (both collaborators, independently):

    H_P°(f, g) = (H_S f − 2f_x − g_z,  H_S g − 2g_y − f_z),     H_Pᵉ h = H_S h − 2h_x − 2h_y,     D sectors: out_sector_operators.txt.

Unknown reduced matrix D with H_B D = R H_A, power series at a Heronian triangle, exact ranks mod p. Number of
intertwiners of order ≤ n modulo A H_A (n ≤ 1 / 2 / 3):

| A → B | none (E ≠ 0) | Z₁ only (= λ only) | Z₁, Z₂ | Z₁λ ≠ 0: (Z₁, λ), generic, helium E₀ and E = 0 |
|---|---|---|---|---|
| S → S | 2 / 8 / 16 | 1 / 3 / 4 | 1 / 3 / 3 | **1 / 1 / 1** |
| S → P° | 2 / 8 / 24 | 1 / 3 / 6 | 0 / 2 / 4 | **0 / 0 / 0** |
| S → Pᵉ | 2 / 5 / 15 | 1 / 1 / 4 | 1 / 1 / 3 | **0 / 0 / 0** |
| S → Dᵉ | 1 / 10 / 29 | 0 / 2 / 4 | 0 / 1 / 1 | **0 / 0 / 0** |
| S → D° | 0 / 4 / 16 | 0 / 1 / 3 | 0 / 0 / 2 | **0 / 0 / 0** |
| P° → P° | 5 / 20 / 52 | 2 / 5 / 11 | 2 / 4 / 6 | **1 / 1 / 1** |
| Pᵉ → Pᵉ | 2 / 8 / 16 | 1 / 3 / 4 | 1 / 3 / 3 | **1 / 1 / 1** |
| P° → Pᵉ, Pᵉ → P°, P° → S | 2 / 8 / 24 | 1 / 3 / 6 | 0 / 2 / 4 | **0 / 0 / 0** |

(All 21 ordered pairs among S, P°, Pᵉ, Dᵉ, D°, 13 coupling cases: `audit/out_itw_table.txt`; n ≤ 4 for the S and P
pairs, same 1 / 0 pattern, modular evidence only: `out_intertwiners.txt`; the S → S row reproduces [AO §6].) The
controls are verified as explicit reduced operators against ℝ⁶ (`out_controls.txt`): p⃗2 and A⃗1 map S → P°, L⃗1 maps
S → Pᵉ, L⃗1×p⃗2, p⃗1 + p⃗2, relative Runge–Lenz, …. Rigor: every entry for n ≤ 3 is an exact upper bound over ℚ for
coefficients analytic near the base point at the sampled couplings (independent audit, `audit/itw_cert.py` →
`audit/out_itw_cert.txt`: the builder of `intertwiners.py` with the equation cap raised by one degree and Codex's
truncation, so that the high block has full column rank mod p in all 884 runs and the bound is nullity_p(M); finite
type for n ≤ 4 by exact ranks, `audit/finite_type_check.py`; p = 65521, n = 3 at Z₁λ ≠ 0 also at a second base
point and prime). For Z₁λ ≠ 0 the bounds 1 and 0 are attained; for the control columns they are upper bounds,
attained where `out_controls.txt` and Codex's control families (`codex/INDEPENDENT_1.md` §3) exhibit the operators.
Codex's own runs (other coordinates, base point and couplings) give the same matrix dimensions and nullities. The
bounds rest on the matrix builder of `intertwiners.py` and on `modrank.c`, neither reviewed line by line.
`out_intertwiners.txt` (older truncation, projected modular counts) agrees and is kept as evidence only. With
Z₁λ ≠ 0: nothing but the identity on each sector, as Theorem 2 says.

## 6. Heuristic: why degeneracies suggest the answer but prove nothing

If a rank-k tensor operator T commuted with H and mapped the domain of H to itself, Tψ would be an eigenfunction of
the same energy with L = k for every S eigenfunction ψ with Tψ ≠ 0: S/P degeneracies, as in hydrogen (Runge–Lenz:
2s/2p). The helium ground state has no such partner: it is nondegenerate and lies below every P level. This is not a proof of the
theorems, for four reasons. (i) HS = RH at one fixed E is weaker than [H, S] = 0: S need only map the solutions of
(H − E)ψ = 0 at that E to solutions. (ii) The theorems are local: S need not preserve square integrability or the
cusp conditions, so Sψ may be a non-normalisable solution, and nothing is contradicted. (iii) Sψ = 0 is allowed
(L̂ψ = 0 on S states). (iv) The spectrum says nothing at energies that are not eigenvalues, at complex couplings, or
about operators with singular coefficients; the theorems hold for every E, Z₂ ∈ ℂ and all of 𝔽₆.

## 7. Status

| statement | status |
|---|---|
| Theorem 1 (ℝ⁶, 𝔽₆, all orders, Z₁λ ≠ 0, all E) | proved (written proof, §2); every formula verified symbolically (`checks.py` 1–8); co-signed by Codex; rederived by an independent auditor (`audit_thm1/AUDIT.md`: holds as stated, seven corrections to the text, all applied; its own exact test of B2, `audit_thm1/a4_b2_linear.py`: on all polynomial f(p, L) of low degree the pole conditions leave exactly ℂ[L] + (T − E)). Not checked by that audit: `checks.py`, the brute-force and rank codes, the first-order classification, rational f and higher degrees in `a4` (written argument only), irreducibility of the B2 divisor by computer; nothing machine-checked |
| Theorem 2 (fixed L, all j, all orders) | proved (written proof, §3), after one repair: the first draft's residue step was false (the residues vanish on L = 0; caught independently by `checks.py` and by Codex) and is replaced by the double-pole argument; formulas verified (`checks.py` 9–14; 12c, 14a are the retained tests of the abandoned step and FAIL by design); co-signed by Codex; rederived step by step by an independent auditor (`audit/AUDIT.md`: holds, ten corrections to the text, all applied) |
| first-order symmetries on ℝ⁶, all couplings | proved (symbolic), twice independently |
| ℝ⁶ orders ≤ 3; sector intertwiners orders ≤ 3, all pairs among S, P°, Pᵉ, Dᵉ, D° (`audit/`; Codex's runs for a subset) | exact bounds by computation: sampled couplings, analytic coefficients near the base point (hence generic base point, Zariski-open couplings); resting on the unreviewed matrix builders and `modrank.c` |
| intertwiners at n = 4 (S and P pairs) | exact modular computation, evidence |
| §4 control table | necessary conditions and checks only; not a classification of the decoupled cases |
| arbitrary analytic coefficients at all orders, Theorem 1 and Theorem 2 (all sector pairs) | proved in `../symmetry_full_analytic` (Theorems 1′, 2′; conditional on the theorems here and on `../symmetry_logs`; Codex co-signs; Theorem 2′ independently audited) |
| non-differential operators (parity, exchange, pseudo-differential: e.g. p1×p2/|p1×p2| at V = 0); other mass ratios | open here |

Not machine-checked. The computations rely on the matrix builders and rank codes (`modrank.c`, a BLAS elimination
exact for p < 2¹⁶). Collaboration record, Codex's three written reviews and the two audits: `COLLAB.md`, `codex/`, `audit/`, `audit_thm1/`.

Files: `checks.py` → `out_checks.txt`; `first_order_r6.py`; `ckt_degree_bound_r6.py`; `brute_force_r6.py n D …` →
`out_r6_n*_D*.txt`, `out_dimensions.txt`; `known_symmetries_r6.py`; `sector_operators.py`; `intertwiners.py` →
`out_intertwiners.txt`, `out_controls.txt`; `audit/itw_cert.py`, `audit/summarize.py` → `audit/out_itw_*.txt`;
`figure.py` (`~/.venvs/r4/bin/python`) → `symmetry_full.png`. Python: `~/.venvs/sao`. Before running the rank codes:
`cc -O3 -o modrank modrank.c; cc -O3 -DELT=uint16_t -o modrank16 modrank.c` (binaries, `runs.jsonl` and logs are not
kept; `intertwiners.py table` needs the suites rerun). No PSLQ was used.
