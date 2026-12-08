# Symmetry operators of the helium S-state equation at all orders

    H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E   on functions of (r1, r2, r12)

r1, r2, r12: electron–nucleus and electron–electron distances; V := −Z₁/r1 − Z₂/r2 + λ/r12. S is a *symmetry* if
HS = RH for some differential operator R, and *trivial* if S = AH + κ, κ ∈ ℂ. With w = (r1² − r2², 2r⃗1·r⃗2,
2|r⃗1×r⃗2|), |w| = ρ² = r1² + r2², w3 = 4·(area of the triangle), H has the flat form H♭ = Δ₃ − Ũ on ℝ³ ∋ w,
Ũ = (V − E)/(2|w|) − 1/(4w3²), H♭ = g∘(fH)∘g⁻¹, f = −1/(2|w|), g = √w3 (see `../symmetry/README.md` §1).

**Theorem.** Let Z₁ ≠ 0 and λ ≠ 0 (Z₂, E ∈ ℂ arbitrary). Let H be the operator above in the coordinates (r1, r2,
r12), and let S be a differential operator of any finite order whose coefficients lie in 𝔽 = ℂ(r1, r2, r12, w3, ρ)
(𝔽 ⊃ ℂ[w, |w|^{1/2}]). If HS = RH, then S = AH + κ with κ ∈ ℂ and A with coefficients in 𝔽.

Proof: §1–§3. Separately, §6 certifies by exact computation that for orders ≤ 6 and sampled couplings every symmetry
with coefficients analytic near the base point is trivial. Full proof text: this file at commit a9726f0.

## 1. Setting

* **Phase space.** T*(space of triangles): coordinates r = (r1, r2, r12), momenta ξ. Planar lift: q1, q2, p1,
  p2 ∈ ℂ², L = q1∧p1 + q2∧p2 = 0, T = ½(p1² + p2²): rotation-invariant functions on {L = 0} are the functions on the
  quotient, with the same Poisson brackets; for fixed non-collinear q, {p : L(q, p) = 0} ≅ ξ-space linearly.
* **Coefficient field.** 𝔽 is closed under differentiation; it is the same in the coordinates r and w. The theorem
  transfers to fH (f ∈ 𝔽) and to gHg⁻¹ (∇g/g over 𝔽), hence to H♭; it is not claimed for H times a factor outside 𝔽.
* **Characters.** 𝔽 is Galois over ℂ(r1², r2², r12²) with group (ℤ₂)⁵, the sign changes of r1, r2, r12, w3, ρ,
  acting on phase space by cotangent lifts. The kinetic operator is invariant; −Z₁/r1 is odd under the first sign
  change only, etc. Operators and symbols split into 32 character components.
* **Grading.** deg(a(r)∂^α) := homogeneity degree of a, whatever α. Every element of 𝔽 expands in homogeneous
  elements of degrees d, d − 1, …, with a largest one. H = (T̂₂ − E) [degree 0] + (T̂₁ + V) [degree −1], T̂₂, T̂₁ the
  order-2 and order-1 parts of −½Δ: large r at fixed E is free motion on the shell T = E perturbed by V (any E).
* **Symbols.** Symbol of a(r)∂^α: a(r)(iξ)^α; leading symbol of −½Δ: T(r, ξ) = ½g^{ij}ξᵢξⱼ. A∘B = Σ_γ
  ((−i)^{|γ|}/γ!) ∂_ξ^γA ∂_r^γB (each ∂_r lowers the degree by one). {A, B} := ∂_ξA·∂_rB − ∂_rA·∂_ξB, X_A := {A, ·}.
* **Reduced form.** The ∂²/∂r1²-coefficient of H is −½, so S = AH + S_red uniquely, S_red of degree ≤ 1 in ∂/∂r1, A
  and S_red over 𝔽. Only constants are both reduced and trivial; a symbol of degree ≤ 1 in ξ₁ divisible by T − E is
  zero; character and homogeneous components of a reduced symbol are reduced.

## 2. Step A: from the operator to a first-order transport problem

Let S ≠ 0 be a reduced symmetry, d the largest homogeneous degree of its coefficients, s⁰(r, ξ) the symbol of the
degree-d part (all differential orders together), s¹ that of the degree d − 1 part; ρ⁰, ρ¹ the same for R;
Q(s⁰) := the terms without V (built from s⁰, m and the invariant kinetic operator). The graded parts of HS = RH are

    degree d:      (T − E)s⁰ = ρ⁰(T − E)                    ⇒ ρ⁰ = s⁰
    degree d − 1:  −i{T, s⁰} = (ρ¹ − s¹)(T − E)             ⇒ {T, s⁰} = m·(T − E),  m polynomial in ξ
    degree d − 2:  {T, s¹} + {V, s⁰} − mV + Q(s⁰) ≡ 0   mod (T − E)

*Only two characters survive in s⁰.* On the shell each character component s⁰_χ is constant along free orbits. On a
generic free orbit q_i + tp_i of the lift, r1², r2², r12² are quadratics in t with simple, pairwise distinct roots,
ρ² is quadratic (linear if E = 0) with simple roots distinct from those, and w3 ∝ q1∧q2 is a polynomial in t. A
component with character involving r1, r2, r12 or ρ is (product of those radicals) × (rational in t); the square of
a nonzero constant of that form would have odd valuation at a simple root. So s⁰_χ = 0 on the shell, hence is
divisible by T − E, hence zero (reduced). Only the trivial and the w3 character occur in s⁰ and in m.

*Projection.* Hence Q(s⁰) has no component odd in r1, and the r1-odd part of the degree d − 2 equation is

    (★)   X_T s¹₁ ≡ Y V₁ + m V₁   mod (T − E),     Y := X_{s⁰},   V₁ = −Z₁/r1,

s¹₁ := the part of s¹ odd in r1 and even in r2, r12, ρ; it is r1 × (function even in r1), polynomial in ξ. The same
holds for r2 and r12. (★) is classical: the quantum terms Q have dropped out by parity.

## 3. Step B: (★) for one nucleus and for r12 forces s⁰ ∈ ℂ

On the lift: D := X_T = p1·∂_{q1} + p2·∂_{q2}; a = p1², b = p2², c = p1·p2, π = p1∧p2, ℓ = q1∧p1, B₁ = q1·p1,
Q₁ = q1² = r1². Then Da = 0, DB₁ = a, DQ₁ = 2B₁, and on the shell [D, Y] = mD: D(YG) = Y(DG) + m·DG for invariant G.

**B1. Residues ⇒ Ya = Yb = Yc = 0 on the shell.** τ := (YB₁ − (B₁/a)·Ya)/a satisfies Dτ = m and is rational on the
lift (no logarithm). P := YQ₁ − τ·DQ₁ has D²P = 2Ya, D³P = 0. From (★),

    D(s¹₁ − τV₁) = (Z₁/2)·P/Q₁^{3/2}.

On a generic line of the shell (a ≠ 0, Q₁ with simple roots) s¹₁ − τV₁ is z × (rational in t) on the rational curve
z² = Q₁(t), so its differential has zero residues; the right side times dt has residue ±(Z₁/2)·Ya/a^{3/2} at the two
points at infinity. Hence Ya = 0 on the shell (Z₁ ≠ 0). The same with q = q1 − q2, v = p1 − p2 for the e–e term
(λ ≠ 0) gives Y(a + b − 2c) = 0, and Y(a + b) = 0 because the shell is preserved. E = 0 is included (lines with
p1² + p2² = 0, a ≠ 0, |p1 − p2|² ≠ 0). Each charge is isolated by its character.

**Descent to the momenta.** X_a, X_b, X_c are the constant shears ∂_q along (2p1, 0), (0, 2p2), (p2, p1); for π ≠ 0
they span the 3-dimensional hyperplane {q : L(q, p) = 0}. So s⁰ restricted to the shell is a rotation-invariant
rational function f of p alone, on M_E := {p ∈ ℂ⁴ : ½(p1² + p2²) = E}.

**f is a polynomial.** If f = A/B had a pole along a divisor 𝒟 ⊂ M_E, take generic p⁰ ∈ 𝒟 (A(p⁰) ≠ 0) and q⁰ with
L(q⁰, p⁰) = 0 at which the coefficients of s⁰ are regular (the hyperplane L(·, p) = 0 lies in the zero set of a
common denominator G(q) only for p on finitely many lines); B(p)s⁰(q, p) = A(p) at (q⁰, p⁰) gives A(p⁰) = 0. M_E is
a smooth quadric (E ≠ 0) or the nondegenerate 3-dimensional quadric cone (E = 0), both normal, so f, having no polar
divisor, is regular: a polynomial in a, b, c, π (ab = c² + π²). Then s⁰ = f + k(T − E), k polynomial in ξ over 𝔽;
replacing s⁰ by f replaces s¹₁ by s¹₁ − kV₁ (same class), and now m = 0 and τ = 0 may be chosen.

**B2. Poles in the momenta ⇒ f constant.** With u := ∂f/∂p1, (★) reads Ds¹₁ = Z₁(q1·u)/r1³, solved by

    s¹₁ = −Z₁ (q1∧u)/(ℓ r1);      for the pair:   s¹₁₂ = λ (q∧ω)/((q∧v) r12),   ω := ∂f/∂p1 − ∂f/∂p2.

The solution is unique in its character (the difference of two is a flow invariant odd in r1, excluded as in §2), so
ℓ·r1·s¹₁ = −Z₁ q1∧u holds wherever s¹₁ is regular in q; likewise for the pair.
*Nuclear divisor.* At p ∈ M_E, π ≠ 0, q1 = αp1, q2 = βp2 (α, β ≠ 0): L = 0, ℓ = 0, q is not collinear, and
generically s¹₁ is regular there. The identity gives p1∧∂f/∂p1 = 0, i.e. (π∂_c − c∂_π)f = 0 on a dense subset of
M_E, hence identically; this operator generates the rotations of (c, π) at fixed a, b, whose polynomial invariants
modulo c² + π² = ab are ℂ[a, b]. On the shell: f = φ(a − b).
*Electron–electron divisor.* Now ω = 2φ′·(p1 + p2). At q = q1 − q2 = tv (t ≠ 0), q2∧(p1 + p2) = −tπ, π ≠ 0: L = 0,
q∧v = 0, q∧(p1 + p2) = 2tπ ≠ 0, and (q∧v)·r12·s¹₁₂ = λ q∧ω gives φ′ = 0. So f is constant on the shell. ∎

**Proof of the theorem.** For a nonzero reduced symmetry S with top degree d, A and B give s⁰ − κ ∈ (T − E); s⁰ − κ
is reduced, so s⁰ = κ, and s⁰ ≠ 0 of degree d forces d = 0. Then S − κ is a reduced symmetry which, if nonzero, has
top degree < 0, while the same argument gives degree 0. Hence S = κ. ∎

## 4. Checks and controls

`first_order_checks.py` (Codex: `codex/independent_checks.py`) verifies the primitives, the residue and the rank and
tangency of the shears symbolically, and, by exact linear algebra, that among polynomials in (a, b, c, π) of
momentum degree ≤ 5 modulo the shell only constants pass (★) (helium and (Z₁, λ); E = −2.9 and 0): a finite check of
B2. Controls: for Z₁ only or (Z₁, Z₂) the test keeps the known symmetries (a − b ≙ h₁ − h₂, ℓ² ≙ L₁², …:
one-electron energies, angular momentum), and its count is ≥ the §6 count at every order ≤ 5 (necessary only).

## 5. Remark: Morales–Ramis at the Wannier point (`wannier_mr.py`; argument only; known in substance)

At the Wannier Darboux point r⃗1 = −r⃗2, normalised by V′(c) = c (Z₁ = Z₂ = Z, λ = 1), the nontrivial
potential-Hessian eigenvalues are λ_W = −8Z/(4Z − 1) and λ_b = 4Z/(4Z − 1) (twice); for Z = 2, 9 − 8λ = 191/7 and
−1/7. The Morales–Ramis necessary condition for meromorphic Liouville integrability at homogeneity −1 is "9 − 8λ an
odd square" (their theorem, as stated in Maciejewski–Przybylska–Yoshida (MPY), arXiv:nlin/0701057, Thm 1.1; it
obstructs Liouville integrability only). 9 − 8λ_b = 1 − 8/(4Z − 1) < 1 fails it for every Z > 1/4;
9 − 8λ_W = 25 + 16/(4Z − 1) fails it for Z > 5/12 (and for all but a discrete set of Z in (1/4, 5/12)). A published
proof that classical helium is not integrable by this method exists: Stuchi–López-Castillo–Almeida, J. Math. Phys.
47 (2006) 093506, after Almeida–López-Castillo–Stuchi, J. Phys. A 36 (2003) 4805 (abstracts only read; their
Darboux point and whether the nucleus is fixed were not checked), so no novelty is claimed here. One extra
integral is not Liouville integrability, hence Ziglin. *If* (i) the two normal blocks have joint
identity component SL(2) × SL(2) (argued from exponents only) and (ii) Ziglin's lemma (MPY Lemma 2.1) applies to the
reduced system at the collinear configuration (checked numerically only), then L = 0 helium (Z > 5/12, apart from
exceptional Z where the argument for (i) fails) has no first integral independent of H meromorphic near the
complexified Wannier orbit at energy ≠ 0. (i), (ii) are not proved.

## 6. Exact computation for orders ≤ 6 (`brute_force.py`, `modrank.c`)

Unknowns: S = Σ_{α₁ ≤ 1, |α| ≤ n} a_α(x)∂^α in the flat form, a_α power series at a rational base point x⁰;
equations: Taylor coefficients of the reduced form of H♭S, with a_α truncated at degree D_k = D − (n − k), k = |α|,
D = 2n + 5 (`slope=1`); equations needing a missing coefficient are dropped. No structure assumed.

**Injectivity lemma (n ≤ 6).** A reduced symmetry of order ≤ n, analytic near x⁰, whose coefficients a_α vanish at
x⁰ to degree 2|α| inclusive, is zero. *Idea:* the order-(n+1) part of H♭S = RH♭ says ξ·∇σ_n ≡ 0 mod |ξ|² for the top
symbol σ_n: it is the reduced representative of a rank-n conformal Killing tensor of flat ℝ³, a polynomial of
degree ≤ 2n (`ckt_degree_bound.py`: exact rank over ℚ, n = 1…6, no solution homogeneous of degree 2n + 1; consistent
with Eastwood 2005, recalled, not quoted). So σ_n = 0; descend in n.

**Certificate.** Order the unknowns by θ = degree − 2|α|; split the columns into high (θ > 0) and low (θ ≤ 0, l of
them), M = [M_hi | M_lo]. Over a field K the low jets extending to a solution of the kept equations have dimension
J_K = l − rank_K(M) + rank_K(M_hi); by the lemma J_ℚ bounds the dimension of the space of reduced analytic
symmetries of order ≤ n. rank_p(M) ≤ rank_ℚ(M), but rank_ℚ(M_hi) needs an upper bound, which is exact: the columns
of the two top degree layers of M_hi (a_α y^m with |m| = D_k or D_k − 1) receive only kinetic contributions (every
potential term lands in a dropped equation), so they are the same integer columns for every potential, coupling and
base point; N = 161, 340, 615, 1006, 1533 (n = 2…6) independent kernel vectors supported on them are computed modulo
primes, lifted to ℚ, verified exactly (`hi_kernel_certificate.py`). N is the modular nullity of M_hi in every run:

    J_ℚ ≤ l − rank_p(M) + (#hi − N) = J_p   (printed as J_w(0) in `out_cert_n*_D*.txt`).

| couplings | n ≤ 2 | ≤ 3 | ≤ 4 | ≤ 5 | ≤ 6 |
|---|---|---|---|---|---|
| kinetic only | 26 | 70 | 155 | 301 | – |
| E | 8 | 16 | 36 | 63 | – |
| Z₁ or λ, with or without E | 3 | 4 | 8 | 10 | 17 |
| Z₁, Z₂, with or without E | 3 | 3 | 7 | 8 | 14 |
| Z₁, λ (± E); helium at E₀ (ground-state energy) and E = 0; generic; H⁻ | **1** | **1** | **1** | **1** | **1** |

Entries: upper bounds over ℚ for the number of symmetries of order ≤ n, constants included (p = 2147483629; n = 6:
p = 65521, run for Z₁, (Z₁, Z₂), (Z₁, λ) at E = 0, helium at E = 0 and E₀, H⁻; E₀ entered as the decimal
−2.903724377034120). Bottom row: the constant attains the bound 1, so for the couplings run every symmetry of
order ≤ n ≤ 6 analytic near x⁰ is AH + const. Other rows: bounds only. The N kernel vectors do not depend on x or
the potential and rank(M(x)) is one rank of a matrix analytic in x, so J(x) ≤ 1 for generic x, and a symmetry
analytic on an open set is trivial on each component; the minors of M being polynomial in the couplings, the same
holds on a nonempty Zariski-open set of couplings containing the computed ones, not at every coupling with Z₁λ ≠ 0.

## 7. Status

| statement | status |
|---|---|
| Theorem (𝔽, all orders, Z₁λ ≠ 0, all E; §1–§3) | proved (written proof); formulas verified symbolically; B2 also checked by exact linear algebra to degree 5 |
| §6: orders ≤ 6, analytic coefficients, sampled couplings (generic base point, Zariski-open couplings) | certified by exact computation |
| §4 controls; §5 Morales–Ramis remark | verified by computation; argument only, and known in substance (Stuchi et al. 2006) |
| order ≥ 7 with coefficients outside 𝔽 (logarithms, non-integer powers, any multivalued analytic coefficient); analytic coefficients at every complex coupling; other mass ratios; non-differential operators | open here (the first: `../symmetry_logs`) |

Review: Codex co-signs the theorem and, within the sampled/generic scope, the §6 certificate (`codex/REVIEW_3.md`);
not §5. Not machine-checked. §6 relies on the matrix builder and `modrank.c` (one prime for the full rank; one base
point at n = 6, two at n = 5, three at n = 4; ranks re-run by Codex in part).

Files: `brute_force.py n D weighted slope=1` → `out_cert_n*_D*.txt` (`out_brute_*`: evidence only); `cc -O3 -o
modrank modrank.c; cc -O3 -DELT=uint16_t -o modrank16 modrank.c` (`SAO_P=65521`: 16-bit prime). No PSLQ was used.
