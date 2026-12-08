# Audit of README §3 (Theorem 2, fixed L)

Independent auditor (Claude agent, not the author of the README; Codex's reviews were read only after my own
derivation was finished). Scope: `../README.md` §3 and what it uses from §1–§2 and from `../symmetry_all_orders`.
Nothing outside this folder was modified.

## Verdict

**Theorem 2 holds with listed corrections.** I rederived every step of §3 and found no false step and no missing
hypothesis. The corrections are to the text of the proof (one sentence that is wrong as written, one wrong citation,
four places where a needed argument is absent); none changes the statement. The computational evidence is also
stronger than the README says: every "modular evidence only" entry of the intertwiner table can be, and now is,
an exact upper bound over ℚ (§C).

## A. Step by step

"derived" = I rederived it by hand from the definitions; "computed" = checked by my own exact script
(`audit_checks.py`, outputs `out_audit_checks.txt`); "read" = read and found plausible, not rederived.

| # | step of §3 | my result | how |
|---|---|---|---|
| 1 | restricted operator = row Sᵢ = Σ a_{iα}(q)∂_r^α; unique reduced form (degree ≤ 1 in ∂_{r1}) for rows | correct: H_𝒮 has leading part −½∂²_{r1}·1, so right division of a row is the scalar division | derived |
| 2 | sym(H∘S) = h_S s − i p·∇_q\|_ξ s − ½Δ_q\|_ξ s; DY = iYc¹, Yc⁰ = −½ΔY | correct. (ΔY = 0 for the harmonic covariants, so c⁰ = 0.) | derived; ΔY = 0 computed j ≤ 3 (T1) |
| 3 | frame Y_{μi} invertible over ℂ(q) | correct for all j: natural covariants ↔ forms g_j(X, Y) in the plane, unnatural ↔ Z·g_{j−1}(X, Y); neither is divisible by X² + Y² + Z², so the 2j + 1 harmonic projections are independent | derived; computed j ≤ 3 (T1) |
| 4 | graded equations for λ = sY⁻¹: ρ⁰ = s⁰; Dλ⁰ = ν(T − E); the frame absorbs c¹; degree shift | correct. −iD(λY) − λYc¹ = −i(Dλ)Y exactly. Within one parity all Yᵢ have the same degree (j or j + 1), so the shift is a constant | derived |
| 5 | only trivial and w3 characters in λ⁰; r1-odd part is the scalar (★) | correct, with the Galois group acting at fixed Cartesian p (see correction 4) | derived |
| 6 | B1 on C with an arbitrary extension of λ⁰ | correct. Everything B1 uses is {λ̃, G} and {T, {λ̃, G}} for rotation invariants G; two extensions differ by ΣaᵢLᵢ (and the off-C part of {T, λ̃} is ΣbᵢLᵢ), and {Lᵢ, G} = 0, Lᵢ = 0 on C. The shears are tangent to C, so the conclusion is intrinsic | derived; shear rank computed (T3) |
| 7 | λ⁰ ≡ f(p) on C ∩ shell, f = f₀(p) + (n̂·π) f₁(p) | correct (q = αp1 + γp2, βp2 + γp1 on the fibre; w3 = 2(αβ − γ²)√(π·π)) | derived |
| 8 | B2 on C: only in-plane rotations; f need not be a polynomial | correct, but the argument is not the one of [AO] (corrections 2, 3) | derived; primitive and Lie algebra computed (T3, T4) |
| 9 | f = F(n̂), F rational on the sphere; d = 0; s⁰ = Ψ(q) exactly; ν = 0 | correct (descent of f₁ needs one line, correction 3) | derived |
| 10 | degree −2 equation, right side ΔF + 2∇F·∇Y Y⁻¹ = Σ I⁻¹_{ab}h_{ab} = G₀/N² | correct; with s⁰ independent of ξ and ρ¹ = s¹ *every* other term vanishes identically (V, T₁, the second-order composition term, ∂_r c¹) — not only by character. The potential does not enter at all | derived; computed (T2) |
| 11 | local-ring argument ⇒ (3.1) | correct. B is a domain (Gauss), N is prime in B, DN ≢ 0 and non-unit mod N, G₀ mod N in the residue field. Poles of κ on other divisors are units of 𝒪. E = 0 included; the degree argument for E = 0 is also correct | derived; finite test computed (T5) |
| 12 | solving (3.1): F = c + c′D(R_n̂(π)) | correct result; the sentence proving it is wrong as written (correction 1); real-analyticity needs two lines (correction 5) | derived; computed j ≤ 3 and commutant j ≤ 8 (T6) |
| 13 | D(R_n̂(π)) = parity on the columns; P(L̂) on each parity block; final induction | correct. Ψᵢ = 0 on the absent parity forces c = ε c′; a constant row is P(L̂)\|_𝒮 by irreducibility; S − P(L̂) is reduced of degree < 0, hence 0 | derived |
| 14 | statement about intertwiners | correct; the argument is one clause in the README and needs four lines (correction 6) | derived |
| 15 | unnatural parity, j ≥ 2 | nothing special happens: the proof never uses that a parity block has one column | derived |

### Derivations behind the table (only where the README is silent)

**4, 10. The graded equations with the frame.** Write ρ_k for the symbol of R_k, μ := i(ρ¹ − s¹), D := p·∇_q|_ξ −
∂_rT·∂_ξ (the free flow on C in the coordinates (q, ξ); the first part comes from H∘S, the second from R∘H_𝒮).
Degree d: ρ⁰ = s⁰. Degree d − 1, with s = λY and s⁰c¹ = −iλ⁰DY: −i(Dλ⁰)Y = (ρ¹ − s¹)(T − E), i.e.
Dλ⁰ = ν(T − E), ν = μY⁻¹.
Degree d − 2, modulo T − E:

    i(Dλ¹)Y ≡ iμ(V + T₁ + c¹) + ∂_ξμ·∂_rT + i∂_ξs⁰·∂_rV
              + [−½Δ_q s⁰ + i∂_ξs⁰·∂_rT₁ + ½∂²_ξs⁰:∂²_rT − s⁰c⁰ + i∂_ξs⁰·∂_rc¹].

Every term without V is built from s⁰, μ and Galois-invariant kinetic data, so the r1-odd part is (★). After B,
s⁰ = F(n̂(q))Y(q) has no ξ and μ = 0: all terms vanish except −½Δ_q(FY) − FYc⁰ = −½(ΔF)Y − ∇F·∇Y. Hence
Dλ¹ ≡ (i/2)[ΔF + 2∇F·∇Y Y⁻¹], as in the README, and the other character components of λ¹ are flow invariants
(zero on the shell).

**8. B2 without polynomiality.** Put k := (λ⁰ − f)/(T − E), a rational function on C whose poles lie on
hypersurfaces G(q) = 0 (coefficients of λ⁰) or B(p) = 0 (poles and branch locus of f); ν = Dk. Then
D(λ¹₁ − kV₁) = Z₁(q1·u)/r1³ on C ∩ shell with u = ∂f/∂p1, and q1·u does not depend on how f is extended off
C ∩ shell up to a multiple of B₁ absorbed in k. Planar primitive: D[(q1∧u)/(ℓ r1)] = −(q1·u)/r1³ (T3), so
λ¹₁ − kV₁ = −Z₁(q1∧u)/(ℓ r1) (uniqueness in the r1-odd character as in [AO]). The divisor ℓ = 0 of C ∩ shell is
{q1 = αp1, q2 = βp2} (dimension 7 = 8 − 1); it is not contained in any G(q) = 0 or B(p) = 0, so the left side is
regular at its generic point and q1∧u = 0 there. That is all [AO] needs from polynomiality.
The two vector fields W₁ = rotation of p1 in the plane, W₂ = rotation of v at fixed p1 + p2 generate
{S⊗J : S symmetric 2×2} ⊕ ℂ·(ε⊗1) ≅ gl(2) (by hand: [W₁, W₂] = ½ε⊗1, [W₁, ε⊗1/2] = ½σ_x⊗J). In the coordinates
z_k = p_{kx} + ip_{ky}, z′_k = p_{kx} − ip_{ky} this is GL(2) acting by (g, g^{−T}) on {z·z′ = 2E}, which is
transitive for E ≠ 0 and has a dense orbit for E = 0. f restricted to a slice is rational, so it is constant there.

**11.** With G₀ a unit of 𝒪 = ℂ[q]_(N): κ ∈ B gives Dκ ∈ B, but G₀/N² ∉ B. So κ = b/N^k, k ≥ 1 minimal, b ∉ NB, and
N·Db − k b·DN = G₀N^{k−1}. k ≥ 2: b·DN ∈ NB, DN ∉ NB, NB prime ⇒ b ∈ NB. k = 1: b̄·D̄N = −Ḡ₀ is a unit of B/NB, but
D̄N = −(x² + y²)z vanishes at points of the fibre quadric. B is a domain because L has a unit coefficient in 𝒪 and
the quadric is primitive and irreducible over ℂ(q).

**12.** (a) For a unit axis a ⊥ n̂₀ and k(θ) = F(e^{θa×}n̂₀): k″ + 2k′𝒥_a = 0, so with w = θa
F(e^{w×}n̂₀) = F(n̂₀) + (ζ_wF)(n̂₀)·g(𝒥_w), g(x) = (1 − e^{−2x})/(2x) entire. The right side is real-analytic in w for
|w| < π, and F is rational, so F has no pole and no point of indeterminacy on S² ∖ {−n̂₀}; a second base point covers
−n̂₀. (b) ζ_aζ_b at g with a = ge_α, b = ge_β equals Λ_αΛ_β, and 𝒥_{ge_α} = D(g)𝖩_αD(g)⁻¹, so
{Λ_α, Λ_β}Φ = 2h_{ab}D(g) + Φ{𝖩_α, 𝖩_β}: (3.1) ⇔ the displayed system. (c) After Peter–Weyl
Φ_ν(g) = Σ_{κ,τ} D_{κτ}(g) X^κ_{τν} with constant matrices X^κ, and since Λ_αD = D𝖩_α and the D_{κτ} are independent,
the system says X^κ commutes with 𝖩₃, 𝖩₁², 𝖩₂², {𝖩₁, 𝖩₂}; so X^κ = c_κ + c′_κD(R_z(π)) and
Φ = cD(g) + c′D(g)D(R_z(π)) = (c + c′D(R_{ge_z}(π)))D(g).

**14.** Given H_𝒮′D = RH_𝒮, the row Sᵢ = Σ_l Y′_lD_{li} satisfies the hypothesis with R_m = Σ_k Y′_kR_{km}. Divide
D = A′H_𝒮 + D_red over 𝔽. Then (Y′D_red) is reduced, so by uniqueness of the reduced form and Theorem 2,
Σ_l Y′_l(q)D_red,li = Σ_μ c_μY_{μi}(q). Coefficient of ∂^α, α ≠ 0: Σ_l Y′_l d_l(r) = 0; rotating q gives the same
relation for every component of Y′, and the frame is invertible, so d = 0. α = 0: the left side lies in the
(j′, parity′) isotypic part of the functions on ℝ⁶ and the right side in (j, parity); for 𝒮′ ≠ 𝒮 both vanish; for
𝒮′ = 𝒮 the same independence gives D_red = κ·1.

## B. Corrections to the README text, most serious first

1. **§3 "Solving (3.1)", the Peter–Weyl sentence is wrong as written.** "Φ = C·D(g) with a constant matrix C; then
   the system says that C commutes with …": Φ is a row, Φ = CD(g) would give F = C constant, and a row cannot
   commute with matrices. Replace by A.12(c): Φ_ν = Σ D_{κτ}(g)X^κ_{τν}, each X^κ in the commutant. The conclusion
   F = c + c′D(R_n̂(π)) is right.
2. **§3 B2, wrong citation.** "(this is [AO §3 B2])": [AO] uses that f is rotation invariant (f = f(a, b, c, π));
   here f is not, and the statement needed is the gl(2) dense-orbit fact, which [AO] does not contain. State it
   (A.8). `checks.py` may contain it; the text must.
3. **§3 B1/B2, missing: f is not a polynomial and is two-valued.** [AO] proves "f is a polynomial" and then divides
   by T − E; §3 says only "algebraic". Needed lines: (i) k = (λ⁰ − f)/(T − E) is merely rational and its poles do not
   contain the divisor ℓ = 0 (A.8); (ii) f = f₀(p) + (n̂·π)f₁(p), and the invariant function (n̂·π)f₁ descends to a
   rational function of n̂ because p ↦ p1×p2 has irreducible generic fibres on M_E (then f₁ = h(π), homogeneous of
   degree −1, and (n̂·π)f₁ = h(n̂)). Without (ii) "F rational on the sphere" is asserted, not shown.
4. **§3 Steps A, B1, "all other terms have trivial character".** Say how the Galois group acts on symbols in
   (q, ξ): at fixed Cartesian p, equivalently on coefficients when the operator is written with ∂_x, ∂_y, ∂_z
   (x = r1², y = r2², z = q1·q2), i.e. ξ₁ ↦ −ξ₁ with r1 ↦ −r1. With the naive action on a_{iα}(q) at fixed ξ the
   statement is false, and "κ := the trivial and w3 part" would not be a polynomial in p. Also "trivial" should read
   "trivial or w3".
5. **§3, F real-analytic on S².** "The great-circle solutions are entire" shows analyticity along each circle, not
   joint analyticity nor absence of indeterminacy points; add A.12(a).
6. **§3 last paragraph, intertwiners.** Add A.14 (reduce D first; independence of the covariants over 𝔽 follows
   from the frame; the order-0 term by isotypic components).
7. **§3 "Calculus", D.** "D the free flow restricted to C" but the displayed formula contains only p·∇_q|_ξ; the
   term −∂_rT·∂_ξ of the flow comes from R∘H_𝒮. Harmless for Y, needed for λ.
8. **§3 local ring.** Add "B is a domain" (needed for "k minimal" to give b ∉ NB ⇒ contradiction) and "generic
   non-isotropic e" (Codex's remark; x² + y² ≠ 0 is used).
9. **§3 degree −2 equation.** "Its part of trivial and w3 character is" undersells it: after B the whole right side
   is this expression; V does not occur. Worth saying, because it means (3.1) is a statement about the free
   operator: no differential operator on a sector has top-degree symbol F(n̂)Y unless F solves (3.1), for any
   potential of degree −1.
10. **§5 and §7, status of the intertwiner table.** The entries called "modular projected counts: evidence" can be
    replaced by exact bounds (§C below).

## C. Independent computations

All scripts are mine and are in this folder; none imports `checks.py` or `codex/`.

**C1. `audit_checks.py` → `out_audit_checks.txt`** (exact; sympy / python-flint).

| test | content | result |
|---|---|---|
| T1 | frames j = 1, 2, 3 built from harmonic polynomials: invertible; ζ_aY = 𝒥_aY, [𝒥_a, 𝒥_b] = 𝒥_{a×b}; ΔY = 0; column degrees (j,…, j+1,…) | pass |
| T2 | ΔF + 2∇F·∇Y Y⁻¹ = Σ I⁻¹_{ab}h_{ab} for a generic non-solution F (even and w3-odd parts), j = 1, at a rational 3D point; planar form M_{ab}h_{ab}/N², h_{n̂n̂} = 0 | pass |
| T3 | Π_q = span(∇x, ∇y, ∇z); D²N = 2π; D[−DM/(2πN)] = M/N² on L = 0 (and not off it); collinear fibre, DN, rank-3 quadric; planar Coulomb primitive; shears tangent to and spanning {L(·, p) = 0} | pass |
| T4 | the two in-plane rotations generate a 4-dimensional Lie algebra inside so(4), orbits of dimension 3 on the planar shell at E ≠ 0 and E = 0 | pass |
| T5 | finite test of the local-ring step: κ = b/N^k, b polynomial (q-degree 2k − 1, p-degree ≤ n), Dκ = (h(q1,q1) + h(q2,q2))/N² at random 𝔽_p-points of C ∩ shell, h unknown: every solution has h = 0 and b ≡ 0 on C ∩ shell; (k, n) = (1, 5), (2, 4), (3, 3); E = 1 and E = 0 | pass (h-columns independent: ranks 312 = 309 + 3, 803 = 800 + 3, 1193 = 1190 + 3, same at E = 0) |
| T6 | (3.1) by power series on the sphere, no ansatz, exact ranks over ℚ: solution space of dimension 1, 6, 10, 14 for j = 0…3 (1-jets and 4-jets that extend); every row of D(R_n̂(π)) is a solution (j = 1, 2, 3) and is not with 𝒥 → −𝒥; commutant of 𝖩₃, 𝖩₁², 𝖩₂², {𝖩₁, 𝖩₂} of dimension 2 for j = 1…8, 1 for j = 0 | pass |

T5 is a sanity check of a step that is proved by algebra (A.11); it is modular and covers only denominators N^k. T3
shows why the first draft failed and why polynomiality in p is the whole point: with the denominator π = p1∧p2
allowed, Dκ = G₀/N² *is* solvable for every h.

"Can an operator with leading symbol F(n̂), F not constant, be completed at the next order in the S or P sector?"
is exactly the question Dκ = G₀/N² (A.10: nothing else is in the degree −2 equation, in any sector, each frame
component separately), so T2 + T5 + the algebra of A.11 answer it: no, unless h_{ab} = 0, for any potential.

**C2. Intertwiner table raised to exact bounds: `itw_cert.py` → `out_itw_cert.txt`, `summarize.py` →
`out_itw_table.txt`; `finite_type_check.py` → `out_finite_type_check.txt`.**

What blocked rigor in `../intertwiners.py`: its J(D0) is #low − rank_p(M) + rank_p(M_hi), and rank_p(M_hi) is not
an upper bound for rank_ℚ(M_hi); with its truncation (uniform degree D, equations capped at D − 2) the high block
is never of full column rank (≈ 10³ free high columns in the D = 17 runs), so the difference is unavoidable there.
The repair needs no new mathematics, only Codex's truncation: keep the order-k coefficients to degree D − n + k and
*all* safe equations (degree ≤ D − n + |β| − 2). `../intertwiners.py` already has `slope=1` but caps the equations at
D − 2, which drops the top layer; `itw_cert.py` runs the same builder with that one line changed (D − 1) and columns
ordered by θ = degree − 2|α|. Then in every run the high block (θ > 0) has full column rank mod p, hence over ℚ,
and

    #{intertwiners of order ≤ n analytic at the base point, mod A H_A} ≤ nullity_ℚ(M) ≤ nullity_p(M),

using the finite-type lemma (2k-jets of the order-k coefficients determine a reduced intertwiner, n ≤ 3), which I
re-proved by my own exact rank computation over ℚ (n ≤ 4: 3, 30, 105, 252, 495 columns, full rank; control one
degree lower has kernel 3, 5, 7, 9).

Results (884 runs; n ≤ 1, 2, 3 with D = 6, 8, 9; p = 65521; all 13 coupling cases; for n = 3 the five Z₁λ ≠ 0 cases
again at the second base point with p = 65519):

* high block of full column rank in **all** runs; no run failed;
* for Z₁λ ≠ 0 (five cases): **1 if A = B, else 0**, for all 21 ordered pairs among S, P°, Pᵉ, Dᵉ, D° that I ran
  (the 13 of the README plus Dᵉ → S, D° → S, P° ↔ Dᵉ, P° → D°, Pᵉ → Dᵉ, Pᵉ → D°, Dᵉ ↔ D°), n ≤ 3. In particular
  the README's uncertified entries — order 3 for every pair, S → D°, Dᵉ → Dᵉ, D° → D° at all orders — are now exact
  bounds, and Dᵉ → Dᵉ, D° → D° at n = 3 (not in the README at all) are 1;
* every number of the README table (all columns, n ≤ 1 / 2 / 3) is reproduced exactly; full table in
  `out_itw_table.txt`;
* cross-validation of the builder: with this truncation the matrices have exactly the dimensions of Codex's
  independent builder (`codex/jet_search.py`, other coordinates, other base point, other couplings), e.g. S → Pᵉ,
  n = 3: 2948 × 2809, 2015 high columns; S → P°, n = 2: 2926 × 2538, 2126 high; and the same nullities
  (4, 3, 0 for Z₁; Z₁, Z₂; helium).

Scope of "exact": upper bounds over ℚ for coefficients analytic near the base point at the sampled couplings
(E₀ entered as a decimal); the bound 1 is attained by the identity, the bound 0 trivially. For the control columns
the numbers are upper bounds; attainment is the README's `out_controls.txt`, which I did not recheck. The
certificate rests on the correctness of the matrix builder of `../intertwiners.py` (not rewritten by me; supported by
the agreement with Codex's builder above and by the control columns) and of `../modrank.c` (not reviewed).

## D. Not checked

* Theorem 1 (§2) beyond what §3 reuses (shears, B1 identities, uniqueness of the Coulomb primitive). In particular
  not the so(6) generation and the polynomial section.
* `../checks.py` and its output: not read, not run.
* [AO] Steps A/B were reread and the pieces used here rederived (τ, P, residue at infinity, uniqueness in the odd
  character); the rest of [AO] (§5, §6) was not audited.
* The residue computation at infinity in B1 was rederived by hand, not computed.
* The explicit control operators (`out_controls.txt`), the ℝ⁶ brute-force runs of §5, the first-order
  classification: not rechecked.
* `../modrank.c` and the internals of the matrix builder in `../intertwiners.py`: used, not reviewed line by line.
* Intertwiners at n ≥ 4, sectors with j ≥ 3, and the third base point: not run.
* Nothing here is machine-checked; A is a written rederivation.
