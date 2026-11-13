# Symmetry operators of the helium S-state equation: logarithms, arbitrary analytic coefficients, Dirac

    H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E   on functions of (r1, r2, r12);   flat form  H♭ = Δ₃ − Ũ  on ℝ³ ∋ w,
    Ũ = (V − E)/(2|w|) − 1/(4w3²),  r1² = (|w| + w1)/2,  r2² = (|w| − w1)/2,  r12² = |w| − w2,  |w| = ρ².

S is a symmetry if HS = RH; trivial: S = AH + κ. `../symmetry_all_orders` ("the 𝔽-theorem")
proves triviality for coefficients in 𝔽 = ℂ(r1, r2, r12, w3, ρ), all orders, Z₁λ ≠ 0, and
certifies it for orders ≤ 6 with analytic coefficients at sampled couplings. This directory
removes the restriction on the coefficient class (parts A, B) and treats the Dirac–Coulomb
operator at low order (part C).

Status words: **proved** (written proof here, reviewed by Codex as recorded in §8; not
machine-checked), **certified** (exact computation), **evidence** (numerical / plateau),
**cited** (a published theorem is used and named), **conjecture**.

## Results

**Theorem B (any analytic coefficients, any order).** Let Z₁ ≠ 0, λ ≠ 0, Z₂, E ∈ ℂ arbitrary.
Let S be a differential operator of finite order whose coefficients are analytic in a
neighbourhood of one point x⁰ at which the coefficients of H are analytic (x⁰ real or
complex), and suppose HS = RH near x⁰ for some differential operator R. Then S = AH + κ with
κ ∈ ℂ and A a differential operator with analytic coefficients near x⁰.

No hypothesis on the nature of the coefficients: logarithms, non-integer powers,
exponentials, any multivalued or transcendental functions are covered, because the proof
shows first that the coefficients of a (reduced) symmetry *cannot* be arbitrary: they are
iterated primitives of algebraic functions with unipotent monodromy (Proposition ST).

**Theorem A (logarithms; special case of B with an independent, more elementary proof).**
Same couplings. Let c₁, …, c_m be functions with dc_j ∈ 𝔽·dx (closed 1-forms with coefficients
in 𝔽): ln ρ, ln r1, ln r2, ln r12, ln w3, ln f for any f ∈ 𝔽, the angle θ, any abelian-type
integral over 𝔽. If S has coefficients in 𝔽[c₁, …, c_m] and HS = RH, then S = AH + κ.
(Coefficients rational in the logarithms, iterated logarithms, polylogarithms, powers ρ^ν:
covered by Theorem B, not by the elementary proof.)

Both rest on one new lemma about the 𝔽-proof and on the 𝔽-theorem itself:

**Lemma E1 (one additive primitive).** Same couplings. Let S = S′ + c with S′ a differential
operator with coefficients in 𝔽 and c a function (zero-order term) with dc ∈ 𝔽·dx. If
HS = RH, then c ∈ 𝔽 + ℂ, hence S = AH + κ.

| statement | status |
|---|---|
| Lemma FT (§2): the equation ξ·∇σ ≡ F mod \|ξ\|² on flat ℂ³ is of finite type for every rank n; all derivatives of σ of order 4n + 2 are constant-coefficient differential expressions in F | proved (elementary, all n); ingredients certified for n ≤ 6; sharp order 2n + 1 certified for n ≤ 4 (`finite_type.py`); independently proved by Codex with a different argument (§8) |
| Proposition ST (§3): finite dimension of the space V_n of reduced analytic symmetries; continuation along all paths in U; coefficients are iterated primitives; unipotent monodromy | proved; independently derived by Codex (§8) |
| invariant ⇒ algebraic (§3) | proved, using Grothendieck's comparison theorem in degree 1 (cited) |
| Lemma E1 (§4) | proved |
| Theorem A (§5) | proved (uses E1, the 𝔽-theorem, and the Ostrowski–Kolchin theorem, cited) |
| Theorem B (§6) | proved (uses FT, ST, E1, the 𝔽-theorem) |
| consistency with the order ≤ 6 certificate of `../symmetry_all_orders` §6, which assumed nothing about the coefficients | consistent (that computation is independent of everything here) |
| Part C, Dirac–Coulomb (§7) | see §7: formulation; low orders by computation; no all-orders theorem |

Everything in A and B is conditional on the 𝔽-theorem of `../symmetry_all_orders` (proved
there, co-signed by Codex); nothing here re-proves it.

**How the proposed routes fared.** Route (i) (finite type) works, with one correction to
the expectation: finite type does *not* force the subleading coefficients into 𝔽. The top
symbol is polynomial, but each lower symbol is obtained by integrating a closed system whose
right side contains the potential, so what is forced is "iterated primitives over 𝔽", a
unipotent extension. Route (ii) (monodromy on a finite-dimensional space) then reduces any
such extension to a single additive primitive in the zero-order term, and that case is
killed by going back into the 𝔽-proof (Lemma E1). The log-degree induction is the same
argument in algebraic form and gives Theorem A without finite type.

## 1. Conventions

* All conventions of `../symmetry_all_orders/README.md` §1 (planar lift, characters, grading at
  infinity, symbols, reduced form) are used unchanged; §k of that file is cited as [AO §k].
* Flat form: χ = √w3·Ψ, H♭ = Δ₃ − Ũ = g∘(fH)∘g⁻¹ with f = −1/(2|w|), g = √w3 (`../symmetry` §1).
  S is a symmetry of H iff S♭ = gSg⁻¹ is one of H♭; S = S′ + c ↔ S♭ = gS′g⁻¹ + c; coefficients in
  𝔽 ↔ coefficients in 𝔽 (the logarithmic derivative of g is in 𝔽); trivial ↔ trivial. So each
  statement may be proved in whichever form is convenient.
* Σ ⊂ ℂ³_w: the hypersurface w3·(w·w)·(w2² + w3²)·(w1² + w3²) = 0 (collinear plane, |w| = 0,
  r1r2 = 0, r12 = 0 and its conjugate). U = ℂ³ ∖ Σ. U′ → U: the finite unramified cover on which
  |w|, r1, r2, r12 are single valued; a smooth affine variety with function field
  ℂ(U′) = ℂ(w, |w|, r1, r2, r12) ⊂ 𝔽. 𝒪 := the ring of regular algebraic functions on U′; it
  contains Ũ and all its derivatives, and is closed under ∂/∂w_i.
* Reduced form in the flat picture: degree ≤ 1 in ∂₁. A reduced operator is
  S = Σ_{k=0}^n σ_k(x, ∂), σ_k(x, ξ) homogeneous of degree k in ξ and of degree ≤ 1 in ξ₁,
  coefficients written to the left. Reduced polynomials are a complement of the ideal (|ξ|²).

## 2. Lemma FT: finite type for every rank (proved)

**Lemma FT.** Let σ(x, ξ) be homogeneous of degree n in ξ ∈ ℂ³ and reduced, F(x, ξ)
homogeneous of degree n + 1, both with coefficients germs of analytic (or formal) functions
of x ∈ ℂ³, and

    ξ·∇ₓσ ≡ F   mod |ξ|².                                               (2.1)

Then for every multi-index α with |α| = 4n + 2 and every coefficient σ_i of σ there is a
constant-coefficient differential operator Q_{α,i}(∂) with ∂^α σ_i = Q_{α,i}(∂)F. In
particular: for F = 0 the solutions are polynomials of degree ≤ 4n + 1 (conformal Killing
tensors; the true bound is 2n, not needed); for any F the solutions form an affine space
over that finite-dimensional space; a solution is determined by its (4n + 1)-jet at a point.

*Proof.* (1) The null cone {|ξ|² = 0} is parametrised by ξ(π) = (π₀² − π₁², i(π₀² + π₁²), 2π₀π₁).
Restriction to it identifies polynomials of degree n modulo |ξ|² (equivalently reduced
polynomials) with binary forms of degree 2n in π, by a constant invertible matrix. Write
σ(x, ξ(π)) = Σ_{j=0}^{2n} σ_j(x) π₀^{2n−j} π₁^j, same for F with 2n + 2. Since
ξ(π)·∇ = π₀²∂_u + π₀π₁∂_v + π₁²∂_w with ∂_u = ∂₁ + i∂₂, ∂_v = 2∂₃, ∂_w = −∂₁ + i∂₂, (2.1) is

    ∂_u σ_j + ∂_v σ_{j−1} + ∂_w σ_{j−2} = F_j,      j = 0, …, 2n + 2      (σ_k = 0 outside 0…2n).

(2) By induction on j, ∂_u^{j+1}σ_j ∈ ℤ[∂]·F:
∂_u^{j+1}σ_j = ∂_u^jF_j − ∂_v(∂_u^jσ_{j−1}) − ∂_w∂_u(∂_u^{j−1}σ_{j−2}). Hence (ν·∂)^{2n+1} applied to any
coefficient of σ lies in ℂ[∂]·F for the null vector ν = (1, i, 0). The system (2.1) is
covariant under SO(3, ℂ) acting on x and ξ simultaneously, and SO(3, ℂ) is transitive on null
directions; so the same holds for every null ν.
(3) The polynomials (ν·k)^N, ν null, span the harmonic polynomials 𝓗_N of degree N. The ideal
generated by 𝓗_N contains every polynomial of degree 2N: the image of 𝓗_N ⊗ P_N → P_{2N} is
SO(3)-invariant, P_{2N} = ⊕_{l even ≤ 2N} |k|^{2N−l}𝓗_l (|k|^{2j} := (k·k)^j) is multiplicity free, and the product of
two spherical harmonics of degree N has a nonzero component in every even l ≤ 2N (the
Clebsch–Gordan coefficient ⟨N0, N0 | l0⟩ is nonzero for l even). With N = 2n + 1: every ∂^α,
|α| = 4n + 2, is Σ h_i(∂)q_i(∂) with h_i ∈ 𝓗_N, and h_i(∂)σ ∈ ℂ[∂]F by (2). ∎

Checks (`finite_type.py` → `out_finite_type.txt`, exact): the bijection in (1) for n ≤ 6; the
cofactor identity in (2) for n ≤ 6; 𝓗_N·P_N = P_{2N} for N = 3, 5, …, 13 (ranks 28, 66, 120, 190,
276, 378, full); and the sharp end-to-end statement (every ∂^α σ_i with |α| = 2n + 1 is in the
row module of (2.1), multiplier eliminated) for n ≤ 4. The sharp homogeneous bound for n ≤ 6
is `../symmetry_all_orders/ckt_degree_bound.py`. Codex's independent proof (maximal minors of
the multiplication matrix by p₀ + p₁t + p₂t², bound N = 2m + (m + 1)(2m + 1), m = 2n) is in
`codex/INDEPENDENT_1.md`; either bound suffices below. Write N_k for the order used at
rank k (4k + 2 here).

## 3. Proposition ST: what an arbitrary analytic symmetry looks like (proved)

Let V_n be the space of germs at x⁰ ∈ U of reduced symmetries of H♭ of order ≤ n with analytic
coefficients. (Every analytic symmetry is AH♭ + S_red uniquely, with A, S_red analytic: division
by an operator whose ∂₁²-coefficient is 1.)

**Determining equations, triangular form.** For a∂^α: H♭∘(a∂^α) = a∂^α∘H♭ + 2∇a·∇∂^α + (Δa)∂^α +
a[∂^α, Ũ]. Reducing the last three terms modulo H♭ on the right (∂₁² = H♭ − ∂₂² − ∂₃² + Ũ) lowers
orders only through Ũ. Hence HS♭ = RH♭ implies: for k = n, n − 1, …, 0,

    ξ·∇σ_k ≡ F_k   mod |ξ|²,       F_k = 𝔏_k(σ_{k+1}, …, σ_n),                      (3.1)

𝔏_k a linear differential operator (order ≤ 2 in the unknowns) whose coefficients are
polynomials in Ũ and its derivatives, F_n = 0. These are the parts of differential order
n + 1, …, 1 of the remainder; HS♭ = RH♭ is equivalent to (3.1) **together with the vanishing of
the order-0 part of the remainder** (a scalar identity 𝔏₋₁(σ₀, …, σ_n) = 0; Codex's example:
Ũ = x₁, S = ∂₁ satisfies (3.1) and is not a symmetry). Only the necessary conditions (3.1) are
used for jets and monodromy bounds; the full identity is what is continued. (R = S + the
quotient.)

**Proposition ST.** (a) dim V_n ≤ Σ_{k ≤ n} (2k + 1)·C(N_k + 2, 3) < ∞.
(b) Every element of V_n continues analytically along every path in U; the continuation
along a loop of π₁(U′, x⁰) is again in V_n. So Γ′ := π₁(U′, x⁰) acts linearly on V_n.
(c) Let 𝒫_m be the space of analytic functions F on the universal cover of U′ with
(γ₁ − 1)⋯(γ_{m+1} − 1)F = 0 for all γ_i ∈ Γ′ (𝒫₀ = single-valued functions on U′). The coefficients
of every S ∈ V_n lie in 𝒫_m, m = N₀ + … + N_{n−1}. Consequently the augmentation ideal of ℂ[Γ′]
acts nilpotently on V_n and on every Γ′-stable quotient of it: every nonzero such quotient
contains a nonzero Γ′-fixed vector.
(d) If S ∈ V_n is fixed by Γ′, its coefficients are in 𝒪 ⊂ 𝔽. If S ∈ V_n satisfies
γS − S ∈ ℂ·1 for all γ ∈ Γ′, then the coefficients of σ_k, k ≥ 1, are in 𝒪 and the zero-order
term c = σ₀ satisfies dc ∈ 𝒪·dx.

*Proof.* (a) By Lemma FT applied to (3.1) for k = n, …, 0, σ_k is determined by σ_{k+1}, …, σ_n
(which fix the forcing F_k) and its (N_k − 1)-jet at x⁰.
(b), (c) Descending induction on k. σ_n is a polynomial (FT with F = 0): in 𝒫₀. If σ_{k+1}, …, σ_n
continue along all paths in U and lie in 𝒫_m, so do their derivatives (monodromy commutes with
∂) and so does F_k (coefficients in 𝒪 are single valued on U′; 𝒫_m is an 𝒪-module). By FT every
derivative ∂^ασ_k of order N_k equals Q_α(∂)F_k: a function that continues along all paths and
lies in 𝒫_m. A germ whose first derivatives continue along all paths continues along all paths
(integrate), and if ∂_iF ∈ 𝒫_m for all i then F ∈ 𝒫_{m+1}: (γ₁ − 1)⋯(γ_{m+1} − 1)F has zero
differential, so is a constant, which γ₀ − 1 kills. Apply this N_k times. The mixed-derivative
identities needed for the successive integrations hold on the initial germ, hence on the
continuations. The continued operator satisfies the full analytic identity HS♭ = RH♭ (all
orders of the remainder, including the scalar one) with the continued Ũ, which is Ũ again
for loops in Γ′. For the last sentence of (c): V_n ⊂ (𝒫_m)^{#coefficients} is killed by the
(m + 1)-st power of the augmentation ideal I; if W is a nonzero quotient and j is maximal
with I^jW ≠ 0, then I^jW consists of fixed vectors.
(d) Let S be fixed. σ_n ∈ ℂ[w] ⊂ 𝒪. Suppose σ_{k+1}, …, σ_n have coefficients in 𝒪. Then F_k and
every Q_α(∂)F_k are in 𝒪, i.e. the derivatives of order N_k of σ_k are in 𝒪. Each derivative G of
order N_k − 1 is a single-valued analytic function on U′ whose differential dG is a regular
algebraic 1-form; the class of dG in H¹(U′, ℂ) is zero (it is analytically exact), so by
Grothendieck's comparison theorem (algebraic de Rham cohomology of a smooth affine complex
variety computes its singular cohomology; cited) dG = dG′ with G′ ∈ 𝒪, and G = G′ + const ∈ 𝒪.
Descend to order 0. If only γS − S ∈ ℂ·1: the σ_k with k ≥ 1 are fixed and the argument applies
to them (F_k involves only σ_j with j > k ≥ 1); for k = 0, (3.1) reads ξ·∇σ₀ = F₀ exactly (degree
1 in ξ is reduced), so dσ₀ has coefficients in 𝒪. ∎

Remarks. (1) Nothing in ST uses the particular potential beyond: Ũ algebraic, regular on U′.
For any such potential on flat ℝ³, analytic symmetries of Δ − Ũ of any order have
coefficients that are iterated primitives over 𝒪, with unipotent monodromy; exponentials,
non-integer powers and essential singularities cannot occur. (2) FT holds for formal power
series, so a formal symmetry at x⁰ is determined by a finite jet; that formal symmetries
converge is expected but not proved here. (3) Unipotent does not mean trivial: a Jordan block over the constants is
possible a priori, and it is exactly the case S = S′ + c of Lemma E1.

## 4. Lemma E1: one additive primitive (proved)

Setting of [AO §1–§3], operator H in the coordinates r. Let S = S′ + c be a symmetry, S′ with
coefficients in 𝔽, ω := dc with coefficients in 𝔽. WLOG S′ is reduced. Since
[H, c] = −½(Δc) − (∇c)·∇ (Hylleraas form) has coefficients in 𝔽 and involves only ω,
R = R″ + c with R″ over 𝔽: the identity HS = RH is an identity HS′ − R″H = −[H, c] between
operators over 𝔽.

**Expansion of c.** Let Eul = Σ r_i∂_{r_i} and ω = Σ_{j ≤ j₀} ω^{(j)} the expansion of ω in forms
whose coefficients (in the basis dr_i) are homogeneous of degree j. Each ω^{(j)} is closed and
ℒ_Eul ω^{(j)} = (j + 1)ω^{(j)} = d(ι_Eul ω^{(j)}). Hence

* j ≠ −1: ω^{(j)} = dc^{(j+1)} with c^{(j+1)} := ι_Eul ω^{(j)}/(j + 1) ∈ 𝔽, homogeneous of degree j + 1;
* j = −1: ω^{(−1)} = dc⁰ with c⁰ a local analytic function, in general not in 𝔽
  (c⁰ = κ ln ρ + g(shape), κ = ι_Eul ω^{(−1)} a constant, dg ∈ 𝔽dx); c⁰ is defined up to a constant.

Define the graded parts S^{(d)} := S′^{(d)} + c^{(d)} (d ≠ 0), S^{(0)} := S′^{(0)} + c⁰. The graded
equations of [AO §2] hold verbatim with these parts: c⁰ enters HS′ − R″H = −[H, c] only through
[H^{(j)}, c⁰], whose first-order part has degree j − 1 and whose zero-order part (second
derivatives of c⁰) has degree j − 2: exactly the degrees produced by a scalar coefficient of
degree 0 under the composition rule. (c⁰ is assigned degree 0 for the differentiated
equations although Eul c⁰ = κ; it need not be homogeneous.) Every term in which c⁰ appears
carries at least one derivative of c⁰ and so lies in 𝔽. The expansion of c is formal: no claim
is made that the sum of the c^{(d)}, d ≠ 0, is an element of 𝔽 (ln(1 + 1/r1) shows it need not be).

**Parity.** A homogeneous element of 𝔽 of character χ has degree ≡ |χ| mod 2, |χ| the number
of the radicals r1, r2, r12, ρ in which it is odd (𝔽 = ⊕_ε r1^{ε₁}r2^{ε₂}r12^{ε₁₂}ρ^{ε_ρ}w3^{ε_w}·ℂ(r1², r2², r12²), ε ∈ {0, 1}⁵; the four length
radicals have degree 1, w3 has degree 2, the squared distances degree 2; so the degree mod 2
is ε₁ + ε₂ + ε₁₂ + ε_ρ whatever ε_w). Write ω^{(−1)} in the sign-invariant basis d(r_i²): its coefficients are homogeneous of
degree −2, and a coefficient of character "odd in r1 only" would need odd degree. So **the
components of ω^{(−1)} = dc⁰ in the characters "odd in r1 only" and "odd in r12 only" vanish**
(with either w3-parity). For the same reason a homogeneous s¹₁ of even degree vanishes.

**Case analysis on the top degree d** := the largest d with S^{(d)} ≠ 0 (for the best choice
of the constant in c⁰).

*(i) d ≥ 1 or d < 0.* (If d < 0 then S^{(0)} = 0, i.e. c⁰ = −S′^{(0)} ∈ 𝔽: no logarithm is left
above the top degree.) Then s⁰ = symbol of S^{(d)} has coefficients in 𝔽. s¹ (degree d − 1) has
coefficients in 𝔽 unless d = 1, where it contains c⁰. Step A of [AO §2] uses only s⁰ and gives
the two surviving characters. In the projected transport equation (★) of [AO §2] the term
X_T s¹ contributes, from c⁰, only ⟨∂_ξT, (dc⁰)_{χ₁}⟩, which is zero by parity. So (★) and its e–e
analogue hold with s¹₁, s¹₁₂ in 𝔽[ξ], and B1 of [AO §3] applies verbatim: Ya = Yb = Yc = 0 on the
shell, so s⁰ restricted to the shell is a function of the momenta alone. But s⁰ is homogeneous
of degree d ≠ 0 in q at fixed p (on the lift q ↦ μq keeps Π_q, p and the shell). Hence s⁰ = 0 on
the shell, so s⁰ ∈ (T − E), so s⁰ = 0 because it is reduced: contradiction with the definition
of d. (B2 is not needed when d ≠ 0.)

*(ii) d = 0.* s⁰ = s⁰′ + c⁰ with s⁰′ ∈ 𝔽[ξ] reduced, homogeneous of degree 0 in r. The degree −1
equation is {T, s⁰′ + c⁰} = m·(T − E), an identity in 𝔽[ξ] ({T, c⁰} = ⟨∂_ξT, dc⁰⟩).

 – E = 0: the part of ξ-degree 1 of this identity is {T, s₀ + c⁰} = 0, s₀ the ξ-independent part
   of s⁰′ (the right side m·T has ξ-degree ≥ 2). T is a nondegenerate quadratic form in ξ, so
   d(s₀ + c⁰) = 0: c⁰ ∈ 𝔽 + ℂ.
 – E ≠ 0: on the shell, Φ := s⁰′ + c⁰ is constant along free orbits. Lift to the plane: fix a
   generic q⁰. For q in the slice Π_{q⁰} = {q : L(q⁰, q) = 0} near q⁰ with T(q − q⁰) ≠ 0 put
   t₁ = (T(q − q⁰)/E)^{1/2}, p = (q − q⁰)/t₁. Then L(q⁰, p) = 0, T(p) = E, and (q⁰ + tp, p), 0 ≤ t ≤ t₁,
   is a free orbit on the shell inside {L = 0} from q⁰ to q (L(q⁰ + tp, p) = L(q⁰, p)). So

       c⁰(q) = c⁰(q⁰) + s⁰′(q⁰, p) − s⁰′(q, p),     p = (q − q⁰)·(E/T(q − q⁰))^{1/2}.

   The right side is an algebraic function of q on the slice (s⁰′ is polynomial in p with
   coefficients algebraic in q). The slice maps to the space of triangles by a locally
   biholomorphic algebraic map, so the germ c⁰ is algebraic over 𝔽. An algebraic function
   with differential in 𝔽 is in 𝔽 + ℂ: if X^N + a₁X^{N−1} + … is its minimal polynomial over 𝔽,
   differentiating the relation gives a polynomial of degree < N in c⁰ with leading coefficient
   N∂c⁰ + ∂a₁, which must vanish, so c⁰ + a₁/N is a constant.

 In both cases c⁰ ∈ 𝔽 + ℂ; then s⁰ ∈ 𝔽[ξ] (up to an additive constant), s¹ ∈ 𝔽[ξ] (c^{(−1)} ∈ 𝔽),
 and steps A, B1, B2 of [AO] apply verbatim: s⁰ = κ₀ ∈ ℂ. Replace S by S − κ₀ (still of the
 form S′ + c): its top degree is now < 0 unless all graded parts vanish.

*(iii) all graded parts vanish.* Then the coefficients of S′ of differential order ≥ 1 vanish
(an element of 𝔽 with zero expansion is zero: f(μr) is a rational function of μ), and the
zero-order coefficient a₀ ∈ 𝔽 of S′ satisfies a₀^{(d)} = −c^{(d)} for all d, so da₀ and −ω have the
same expansion, da₀ = −ω, and S = a₀ + c is a constant.

By (i), (ii), (iii): S = κ₀ + κ₁. ∎

What the lemma does not say: nothing about operators whose higher-order coefficients are
outside 𝔽 (that is what §5 and §6 reduce away), and nothing about momentum-dependent
"logarithmic integrals" such as Codex's −Z a^{−1/2} log(q1·p1 + √a r1) [AO §8], which are not
differential operators.

## 5. Theorem A: logarithms by log-degree induction (proved)

Let c₁, …, c_m have dc_j ∈ 𝔽dx. Work in the differential field of germs with the three
commuting derivations ∂/∂r_i; its joint constants are ℂ. Discard c_j until no nontrivial
ℂ-combination lies in 𝔽 + ℂ; by the Ostrowski–Kolchin theorem in its several-derivation form
(cited: Kolchin, "Algebraic groups and algebraic dependence", Amer. J. Math. 90 (1968);
primitives, with all partial derivatives in the base field and no new joint constants, are
algebraically independent over it unless a nontrivial constant combination lies in it;
equivalently the Galois group of a primitive extension is a subgroup of G_a^m) the remaining ones are algebraically independent over 𝔽, so 𝔽[c] is a polynomial
ring and for κ ∈ ℂ^m the shift τ_κ: c_j ↦ c_j + κ_j is an automorphism of 𝔽[c] commuting with all
∂_i and fixing H. Division by H preserves the c-degree of coefficients, so we may consider
reduced symmetries; τ_κ preserves "reduced" and "symmetry".

Induction on the total c-degree D of the coefficients of a reduced symmetry S. D = 0: the
𝔽-theorem. D ≥ 1: for every κ, τ_κS − S is a reduced symmetry of degree < D, hence a constant
λ(κ). So every coefficient of differential order ≥ 1 is τ-invariant, i.e. in 𝔽, and the
zero-order coefficient a₀(c) satisfies a₀(c + κ) − a₀(c) = λ(κ) ∈ ℂ, i.e. a₀ = Σλ_jc_j + k, k ∈ 𝔽.
So S = S′ + Σλ_jc_j with S′ over 𝔽, and d(Σλ_jc_j) ∈ 𝔽dx. Lemma E1: Σλ_jc_j ∈ 𝔽 + ℂ, so λ = 0 by
the choice of the c_j, and S = κ. ∎

## 6. Theorem B (proved)

Let S be an analytic symmetry near x⁰. Pick a point x¹ ∈ U in the neighbourhood, pass to the
flat form there and subtract AH♭ to make S reduced: S♭_red ∈ V_n (germs at x¹). If V_n = ℂ·1, S is
trivial near x¹; then the remainder of S on right division by H in the original coordinates
(∂²/∂r1² has the constant coefficient −½, so the division is analytic on the whole
neighbourhood of x⁰) minus the constant vanishes on an open set, hence identically: S = AH + κ
near x⁰. Suppose V_n ≠ ℂ·1.
1. V_n^{Γ′} = ℂ·1: a fixed element has coefficients in 𝒪 ⊂ 𝔽 (ST (d)), so it is trivial by the
   𝔽-theorem, and a reduced trivial symmetry is a constant.
2. V_n/ℂ·1 is a nonzero Γ′-stable quotient, so it contains a nonzero fixed vector (ST (c)): there
   is S ∈ V_n ∖ ℂ·1 with γS − S ∈ ℂ·1 for all γ.
3. By ST (d), S = S′ + c with S′ over 𝒪 ⊂ 𝔽 and dc ∈ 𝔽dx. By Lemma E1 (transferred to the flat
   form, §1), S is trivial, hence a constant: contradiction.
So V_n = ℂ·1 for every n. ∎

Theorem A follows again (coefficients in 𝔽[c] are analytic near a generic point), and so does
every other class: 𝔽(c), iterated logarithms, polylogarithms, ρ^ν, e^{ρ}, anything analytic.
Not proved here (expected, by the usual regularity of finite-type systems, but neither
written out nor reviewed): formal power series coefficients, and C^N coefficients on a real
open set.

## 7. Part C: the two-electron Dirac–Coulomb operator

(Filled in from `dirac/README.md`; see there for scripts and details.)

### 7.1 Formulation (two independent computations agree on it)

D = H_red − E, the 8×8 first-order operator on (f, g, f′, g′, a, b, a′, b′)(X, Y, Z) of `../dirac`
§1 (`reduced_H`), with separate Z₁, Z₂ and a mass switch μ. A symmetry is a matrix differential
operator S with analytic coefficients near a base point and DS = RD; trivial: S = AD, S = κ·1.

* det σ_D(ξ) = c⁸(|k₁|² − |k₂|²)⁴ and det M_X = 256c⁸X⁴: ∂_X is non-characteristic for r1 ≠ 0. With
  D̃ = M_X⁻¹D = ∂_X + P every S is uniquely AD + S_red, S_red free of ∂_X, and **S_red is a symmetry
  iff [D̃, S_red] = 0** (then R = M_X S M_X⁻¹). No ellipticity is needed (exact; both reports).
* The tangential symbol matrices generate a 4-dimensional algebra (≅ M₂) at each point; its
  commutant is 16-dimensional (≅ M₄). The top symbol of an order-n symmetry is an M₄-valued
  polynomial of degree n on the characteristic cone |k₁| = |k₂|: 16(2n + 1) free functions.
* Exchange and parity are not differential operators and do not appear.

### 7.2 Dimensions of the space of reduced symmetries (constants included)

| case | order 0 | order ≤ 1 | order ≤ 2 | identified |
|---|---|---|---|---|
| helium (Z₁ = Z₂ = 2, λ = 1, c = 137.036; three energies between the two computations) | **1** | **1** | **1** | constants only |
| generic Z₁ ≠ Z₂, λ (three parameter sets) | **1** | **1** | **1** | constants only |
| Z₁, λ ≠ 0, Z₂ = 0 | 1 | 1 | 1 | constants only |
| λ = 0, Z₁ = Z₂ | 1 | 3 | 6 | 1, h₁, K, and their products |
| λ = 0, Z₁ ≠ Z₂; λ = 0, Z₂ = 0 | 1 | 3 | 6 | same operators |
| Z₁ = Z₂ = 0, λ ≠ 0 | 1 | 1 | 2 | 1, P² (total momentum) |
| free, massive | 1 | 3 | ≤ 14 (≥ 7 constructed) | 1, h₁, K, products, P², … |
| massless helium / generic, E ≠ 0 | 2 | 2 | 2 | 1, Γ₅ = γ₅⊗γ₅ |
| massless helium, E = 0 | 2 | 4 | ≤ 6 | {1, Γ₅} ⊗ {1, dilation, …} |
| massless, λ = 0, E ≠ 0; massless free, E ≠ 0 | 2 | 6 | ≤ 16; ≤ 28 | {1, Γ₅} ⊗ {1, h₁, K} |
| massless, Z₁ = Z₂ = 0, λ ≠ 0 | 2 | 2 | ≤ 4 | {1, Γ₅} ⊗ {1, P²} (not verified as a set) |
| massless free, E = 0 | 8 | 88 | ≤ 368 | 8 × (1 + 10 conformal fields); generators inferred, not all constructed |

Status. Orders 0 and ≤ 1: **certified** at the listed specialisations, independently by the
Claude subagent (`dirac/`, base point (1.69, 1.96, 0.70)) and by Codex (`codex/dirac/`, base point
(1, 4, ½)) with different code, base points, energies and couplings; no conflicting number
in any overlapping family. Order ≤ 2: computed by the subagent only (21504 × 22848 matrices,
D = 6); Codex audited the certificate (jet injectivity for n ≤ 2 rerun by Codex; explicit
rational kernel of the high block, 1728 vectors = modular nullity; completeness of the kept
equations) and accepts the exact values 1, 6, 2 where a matching lower bound exists and only
the upper bound 14 for the free case; the order-2 control rows that finished after its audit
(λ = 0 with unequal charges, the massless rows) carry the same certificate but were not
individually audited, and entries written "≤" are upper bounds whose attainment is not shown.
Loose ends in `dirac/`: the exact-rational order-0 script `order0.py` did not finish
(`out_order0.txt` is empty; order 0 rests on the n = 0 jet certificate and on Codex's
independent exact order-0 computation); the completeness of the top-symbol parametrisation
used by the jet-injectivity lemma rests on a written M₂ ⊗ M₄ argument whose exact dimension
check also did not finish in `dirac/` (Codex's rerun of the injectivity ranks for n ≤ 2 is
independent of it). The certificates are Taylor-jet computations with a
modular rank as lower bound, an exact high-block kernel and a jet-injectivity lemma, as in
[AO §6]; they hold at the samples and on a Zariski-open set of parameters around them, not
for every coupling or every energy. For helium this says:

**Certified (orders ≤ 2; analytic coefficients; sampled energies, generic couplings):** every
matrix differential operator S of order ≤ 2 with DS = RD is AD + κ·1.

### 7.3 Controls

λ = 0: h₁ (first order; h₂ ≡ E − h₁ mod D) and Dirac's K = β(Σ·L + 1) (K₁ = K₂ on 0⁺) are found
and verified symbolically; with λ ≠ 0, [H, K] = −λK_Z/r12³ ≠ 0. Z₁ = Z₂ = 0: P² commutes. Massless:
Γ₅. Massless, E = 0: the dilation. A single Johnson–Lippmann operator is parity odd and does not
act on 0⁺; products A₁A₂ do (order ≤ 4, beyond the computed range). So the method reports the
known symmetries where they exist.

### 7.4 How much of the all-orders argument transfers (partial)

Work upstairs: 𝔇 = c α₁·p₁ + c α₂·p₂ + c²(β₁ + β₂) + V − E on ℝ⁶, 16 components; the 0⁺ operator
is its restriction to rotation-invariant, parity-even functions. Grade at infinity as in
[AO §1]: 𝔇 = 𝔇^{(0)} + 𝔇^{(−1)}, 𝔇^{(0)} free with constant coefficients and matrix symbol

    d₀(p) = c α₁·p₁ + c α₂·p₂ + c²(β₁ + β₂) − E,     det d₀ = [(E² − ε₁² − ε₂²)² − 4ε₁²ε₂²]⁴,  ε_i² = c²p_i² + c⁴,

𝔇^{(−1)} = V. Assume c ≠ 0 and **E ≠ 0**. The shell 𝒮_E is the reduced hypersurface
(E² − ε₁² − ε₂²)² = 4ε₁²ε₂², the union of the four branches E = ±ε₁ ± ε₂. Its *regular spectral locus*
𝒮_E^{reg} is the set of points where the zero eigenvalue μ(p) of d₀ is isolated and semisimple
with a 4-dimensional kernel K_p (polarisations), spectral projector P(p), and dμ ≠ 0; it is
dense in every component for E ≠ 0. (At E = 0 the two mixed-sign branches coincide, dim K = 8,
P cα_jP is not scalar, and the statement below is false as it stands: Codex's counterexample,
§8. E = 0 is excluded.)

**Proposition C-A (matrix Step A; proved; first version corrected after Codex's dissent,
§8).** Let S be a matrix differential operator on ℝ⁶ whose coefficients lie in a field of
functions with expansions at infinity in homogeneous elements, bounded above in degree (the
analogue of 𝔽), with 𝔇S = R𝔇; let d be the top degree and s⁰(q, p) the full symbol of the
degree-d part (polynomial in p over that field). Then
(a) for p ∈ 𝒮_E^{reg}, s⁰(q, p) maps K_p into itself; put a(q, p) := s⁰(q, p)|_{K_p} ∈ End(K_p);
(b) s⁰ = b·d₀ with b polynomial in p (i.e. S is trivial to leading degree) iff a ≡ 0 on a dense
    subset of 𝒮_E^{reg} in every component;
(c) a is a matrix-valued free integral: v(p)·∂_q a = 0 on 𝒮_E^{reg}, v = ∇_pμ the group velocity
    (on the branch E = ε₁ + ε₂: v = (c²p₁/ε₁, c²p₂/ε₂)). The rays are again straight lines.

*Proof.* Degree d: d₀s⁰ = ρ⁰d₀, so s⁰ preserves ker d₀ = K_p on the shell: (a), and Q s⁰P = 0
there (Q = 1 − P). (b): near a point of 𝒮_E^{reg}, d₀⁻¹ = P/μ + Q(d′|_Q)⁻¹Q, a simple pole with residue P
in the transverse coordinate μ, so s⁰d₀⁻¹ has no pole along that component iff s⁰P = 0 there,
i.e. (by (a)) iff a = 0; the complement of 𝒮_E^{reg} in the shell has codimension ≥ 2 in p-space
and cannot carry a pole of a rational function; a rational matrix function without polar
divisor on affine space is polynomial. (c): the degree d − 1 part of 𝔇S = R𝔇 is

    d₀s¹ − ρ¹d₀ − i c(α₁·∂_{q1} + α₂·∂_{q2})s⁰ + V·(s⁰ − ρ⁰) = 0.

Multiply by P on both sides on the shell: the first two terms vanish. Off the shell
ρ⁰ = d₀s⁰d₀⁻¹ and, with d₀ = μP + d′ (d′P = Pd′ = 0), Pρ⁰P = μ·Ps⁰P·μ⁻¹ = Ps⁰P, hence also on the shell:
the potential term drops, exactly as h⁻¹s⁰ cancels in [AO §2]. Finally
P cα_j ∂_js⁰ P = P cα_j P ∂_j(s⁰)P + P cα_j Q ∂_j(s⁰) P, the last term vanishes because Qs⁰P = 0 for
all q, and P cα_j P = (∂μ/∂p_j) P (differentiate d₀P = μP). ∎

Checks (`dirac_theory/stepA_matrix_check.py`, 30 digits, real and complex momenta, branch
E = ε₁ + ε₂ only; it does not test singular points or polynomial divisibility): the
determinant formula, rank and semisimplicity of the kernel, P cα_j P = v_j P, Pρ⁰P = Ps⁰P off the
shell for s = b d₀ + f(h₁, h₂), and the controls (h₁: a = ε₁·1; J_z: a = L_z·1, constant along rays
because v_i ∥ p_i).

**Where it stops.** The next equation (degree d − 2) is a matrix transport equation along
straight rays with the Coulomb terms as sources. Its projected source has **not been
derived** here. One expects, besides the scalar terms of [AO §2], derivatives of sections of
the bundle K → 𝒮_E (a connection term), polarisation-transport terms, and inter-branch terms
P(…)Q(d′|_Q)⁻¹Q(…)P; this list is a proposed decomposition, not a calculation. A B1-type
statement would require computing the logarithmic residue of that source in each Coulomb
character as a linear map on End(K_p), separating its scalar and traceless parts, and
showing that its vanishing forces the analogue of the three shear conditions; a
cancellation between the scalar Coulomb logarithm and the matrix terms has not been
excluded, by me or by Codex. This is **not done**. B2 (poles at ℓ = 0) has not been attempted. The finite-type half (the analogue of FT/ST, which
would give a Theorem-B-type reduction to algebraic coefficients) is certified only through
order 2 (Codex, `codex/dirac/REPORT_C.md` §5), conjectural beyond. The "squared operator"
does not help directly: with 𝔇′ of symbol cα₁·p₁ − cα₂·p₂ the product 𝔇′𝔇 has scalar principal
part c²(Δ₂ − Δ₁) (ultrahyperbolic; over ℂ a flat Laplacian, which is why finite type is
plausible), but a symmetry S of 𝔇 gives 𝔇′𝔇S = 𝔇′R𝔇, and nothing forces this to be of the form
R′𝔇′𝔇; so the scalar theorem cannot be quoted.

## 8. Codex: independent derivations, reviews, dissent

Method: for each main claim Codex first answered the question without seeing a proof
(`codex/TASK_1_independent.md` → `codex/INDEPENDENT_1.md`), then attacked the written proofs
(`codex/TASK_2_attack.md` → `codex/REVIEW_AB.md`). Its files are not edited here.

**Independent derivation (before any proof existed).**

| question | Codex, independently | compared with this README |
|---|---|---|
| finite type for all ranks | yes; elementary proof via the maximal minors of multiplication by p₀ + p₁t + p₂t² on binary forms, order N = 2m + (m + 1)(2m + 1), m = 2n (`codex/check_independent_1.py`, m ≤ 8) | same statement, different proof and a different (worse) order; either suffices |
| structure of an analytic symmetry | finite triangular prolongation; finite dimension; continuation; iterated primitives; simultaneous unipotence; warned that "single valued" alone does not give 𝔽 (growth needed) | same; the growth step is replaced in §3 (d) by Grothendieck's theorem, one derivative at a time |
| one additive primitive | d ≥ 2 closed; d = 1 residues survive but B2 uniqueness not closed; **d = 0 undecided** ("the central unresolved step"); d < 0 closed | §4 closes d = 1 (parity kills the χ₁-part of dc⁰; B1 alone suffices for d ≠ 0) and d = 0 (ξ-degree at E = 0; explicit orbit formula + minimal polynomial at E ≠ 0) |
| assembly | conditional on the previous item: fixed vector in V_n/ℂ, exactly the additive extension | same as §6 |

**Attack on the written proofs** (`codex/REVIEW_AB.md`). Verdicts:

| statement | Codex | corrections asked, and what was done |
|---|---|---|
| Lemma FT | **co-sign** | notation |k|^{2j} = (k·k)^j; "a jet determines the solution for fixed F": both adopted |
| Proposition ST | **co-sign with corrections** | (3.1) is necessary, not equivalent: the order-0 remainder is one more scalar identity (counterexample Ũ = x₁, S = ∂₁). Correct; §3 now says so and continues the full identity. The estimates are unaffected |
| Lemma E1 | **co-sign with corrections** | (1) the display of 𝔽 as a direct sum omitted w3: fixed; the parity count is unchanged. (2) "[H^{(j)}, c⁰] has degree j − 1" must be read as filtered: fixed. (3) say that the expansion of c is formal: added. Codex confirms the two repairs it had left open (d ≠ 0 by B1 + homogeneity + parity; d = 0 by the ξ-degree and orbit arguments) |
| Theorem A | **co-sign with corrections** | cite the several-derivation Ostrowski–Kolchin theorem, with joint constants: done |
| Theorem B | **co-sign with corrections** | conditional on the above; base points outside U handled by division in the original coordinates: added to §6. "The assembly has no additional gap." |

Codex found no counterexample to E1 or B and checked that the argument does not kill the
controls: with one Coulomb axis J₁² (symbol ℓ², coefficient degree 2) is a symmetry over 𝔽,
and the proof stops because only two of the three shear conditions are available.

**Points where we differ or where I was wrong.**
* My task file asserted that the one-Coulomb control symmetries "must all have d = 0". False
  (ℓ² has d = 2); Codex is right. The README never used this.
* Codex does not co-sign the side remarks on formal power series and C^N coefficients "just
  from the word standard". Agreed; they are now listed as not proved.
* Scope: Codex's co-signature of A and B is conditional on the 𝔽-theorem of
  `../symmetry_all_orders` (its own earlier co-signature there; a third pass on that
  directory was running in parallel, see `../symmetry_all_orders/codex/REVIEW_3.md` if present)
  and on Grothendieck's and Kolchin's theorems as cited. It did not recertify those.
* No dissent on substance remains for A and B. Part C: see §7.

**Part C.** Codex computed orders 0 and ≤ 1 independently before seeing the subagent's work
(`codex/TASK_C_dirac.md` → `codex/dirac/REPORT_C.md`), then compared and audited
(`codex/TASK_3_final.md` → `codex/REVIEW_FINAL.md`):
* dimension tables: no disagreement in any overlapping family at orders 0, ≤ 1; formulation
  identical (non-characteristic ∂_X, [D̃, S] = 0, 16-dimensional commutant);
* order ≤ 2: Codex had only the interval [1, 9920] for helium (finite type certified, count
  not computed); after auditing the subagent's certificate it accepts 1 (helium, generic,
  Z₁λ), 6 (λ = 0, equal charges), 2 (nuclei absent) as exact at the samples and 14 as an upper
  bound only (free); it asks that "jet injectivity certified for n ≤ 3" in `dirac/README.md` be
  read as n ≤ 2 (no retained n = 3 output), and notes that D = 5 order-2 runs are incomplete
  prolongations, not dimensions;
* Proposition C-A: **dissent on the first version**: E = 0 is a counterexample to the shell
  description and to P cα_jP ∝ P (dim K = 8; tr C = 0, tr C² = 4 for C = Pα₁ₓP at c = 1,
  p₁ = p₂ = (1, 0, 0)); "smooth point" must mean the regular spectral locus of the reduced shell;
  (b) needs vanishing on every component. I checked these and agree; §7.4 now assumes E ≠ 0 and
  restricts to 𝒮_E^{reg}. With these hypotheses Codex agrees with (a), (b), (c) and with the
  degree d − 1 equation. It also judged the first "where it stops" paragraph too definite (no
  projected source at degree d − 2 was derived); rewritten.
* Neither of us sees a completed matrix B1 argument. **No all-orders statement for Dirac.**

**Final verdicts (`codex/REVIEW_FINAL.md`).** FT, ST, E1, Theorem A, Theorem B: **co-sign** as
now written, conditional on the 𝔽-theorem and the two cited theorems. C-A: co-sign of the
corrected statement is implied by its review but the corrected text has not been re-read by
Codex.

**The third pass on `../symmetry_all_orders`** (REVIEW_3.md) had not been written when this
directory was finished: that Codex process (started before this work) was blocked reading
stdin and had used one second of CPU in four hours. Nothing here could take it into account.

## 9. What is still open

Schrödinger (A, B):
* **Machine-checked proof: none.** A and B are written proofs, co-signed by Codex with
  corrections that are now made; they are conditional on the 𝔽-theorem of
  `../symmetry_all_orders` (itself a written, co-signed proof) and on two cited theorems
  (Grothendieck 1966, comparison of algebraic and analytic de Rham cohomology on a smooth
  affine variety, used in degree 1 only; Kolchin 1968, algebraic independence of primitives,
  used in Theorem A only, not in B).
* **Computational confirmation above order 6: none.** The only assumption-free computation
  is the order ≤ 6 certificate of `../symmetry_all_orders` §6. Theorem B predicts the same
  answer (dimension 1) at every order and for every coupling with Z₁λ ≠ 0, not only a
  Zariski-open set; an order-7 run would be an independent test (not attempted: the n = 6
  matrices were 6 GB).
* Formal power series coefficients and finitely differentiable coefficients (expected to
  reduce to the analytic case by finite type; not written out, not reviewed).
* Non-differential operators (integral, pseudo-differential; e.g. the momentum-dependent
  logarithmic "integral" of [AO §8]), nonclassical/conditional symmetries, discrete
  symmetries: outside the definition.
* Other mass ratios, L > 0, and the sharp finite-type order (2n + 1 rather than 4n + 2) for
  all n: not treated (the last one is not needed).
* What Proposition ST gives for the *controls* (one Coulomb axis), where symmetries exist:
  their coefficients must be iterated primitives over 𝒪; all known ones are in 𝔽. Whether a
  control admits a symmetry with a genuinely logarithmic coefficient was not examined.

Dirac (C):
* Orders ≥ 3 for helium; order 2 by a second independent code (it was computed once and its
  certificate audited); exceptional energies/couplings (the certificates are generic);
  the exact free and massless order-2 counts.
* Finite type for all orders (certified for n ≤ 2 only) and with it any Theorem-B-type
  reduction of analytic coefficients to an algebraic class.
* E = 0 for Proposition C-A, and the matrix B1/B2 steps: the projected degree d − 2 source and
  its Coulomb-tail residue in End(K_p). Without them there is **no all-orders statement for Dirac–Coulomb in
  any coefficient class**.
* Non-smooth (cone-supported, `../dirac` §2) solutions make "symmetry on solutions" weaker than
  the operator identity 𝔇S = R𝔇 used here; only the latter was studied.

## Files

| file | content |
|---|---|
| `finite_type.py` → `out_finite_type.txt` | §2: the three ingredients of Lemma FT (n ≤ 6) and the sharp end-to-end statement (n ≤ 4), exact |
| `codex/TASK_*.md`, `codex/INDEPENDENT_1.md`, `codex/REVIEW_*.md`, `codex/check_*.py` | task files given to Codex and its answers (not edited here) |
| `dirac/` | part C: scripts, outputs, its own README (Claude subagent) |
| `dirac_theory/stepA_matrix_check.py` → `out_stepA_matrix_check.txt` | §7.4: numerical checks of Proposition C-A |
| `codex/dirac/` | Codex's independent Dirac computation |

Python: `~/.venvs/sao/bin/python` or `uv run --with sympy python …`. No PSLQ was used.
