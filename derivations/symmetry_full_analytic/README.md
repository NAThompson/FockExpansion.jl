# Symmetry operators of the full two-electron operator: arbitrary analytic coefficients

    H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E      on ℝ⁶ ∋ x = (q1, q2),      L̂ = q1×p1 + q2×p2

`../symmetry_full` (cited [SF]) proves, for Z₁λ ≠ 0: every differential operator S with HS = RH and coefficients in
𝔽₆ = ℂ(q)(r1, r2, r12, ρ, w3) is S = AH + P(L̂) (Theorem 1), and on a fixed-(L, parity) sector nothing else occurs
(Theorem 2). `../symmetry_logs` (cited [SL]) removed the restriction on the coefficients for the L = 0 problem.
Here the same is done for ℝ⁶.

**Verdict.** On ℝ⁶ the restriction on the coefficients can be dropped (Theorem 1′; logarithms: Theorem A′). The port
is not verbatim: the monodromy-fixed symmetries are now the infinite-dimensional algebra U(so(3)) instead of ℂ·1, and
the step "a fixed vector of the quotient is S′ + one additive primitive" becomes "S′ + Σ (primitives)·(elements of
U(so(3)))"; a bimodule argument makes those elements central, and a new Lemma E1′ kills them (Codex proved
the non-central version directly and independently: `codex/INDEPENDENT_1.md` §3, Lemma E_T). For sector
intertwiners (Theorem 2′, Part 2) the two pieces that were missing are supplied: the twisted conformal Killing
equations reduce, by the frame trick, restriction to the plane of the triangle, the Hopf/Kustaanheimo–Stiefel map
and multiplication by a conserved complex momentum of opposite weight, to the flat scalar equations of [SL]; and the
same-sector additive extension is killed as in [SL] Lemma E1. So Theorem 2′ is proved (conditional on [SF] Theorem 2
and [SL]); Codex reached the same proof independently and co-signs this text, and an independent audit confirms it
(§10 lists what the audit took on trust).

**Theorem 1′ (ℝ⁶, analytic coefficients).** Let Z₁ ≠ 0, λ ≠ 0, Z₂, E ∈ ℂ. Let x⁰ ∈ ℂ⁶ (or ℝ⁶) with r1 r2 r12 ≠ 0
there, and let S be a differential operator of finite order with coefficients analytic near x⁰ such that HS = RH
near x⁰ for some differential operator R. Then S = AH + P(L̂) near x⁰, P ∈ U(so(3)), A with analytic coefficients.

**Theorem A′ (logarithms; a corollary).** Same couplings. Let c₁, …, c_m be functions with dc_j ∈ 𝔽₆·dx. If S has
coefficients in 𝔽₆[c₁, …, c_m] and HS = RH, then S = AH + P(L̂), P ∈ U(so(3)) with constant coefficients, A over
𝔽₆[c]. (Such coefficients are analytic germs: Theorem 1′; division by H stays in the ring.)

**Theorem 2′ (sectors, analytic coefficients; Part 2, §6–§8).** Same couplings. For the reduced fixed-(L, parity)
systems H_𝒮 of [SF] Theorem 2 (any integer spins, any pair): every matrix D of differential operators of finite
order with coefficients analytic near a nondegenerate triangle (r1 r2 r12 w3 ≠ 0) and H_𝒮′D = RH_𝒮 is
D = A·H_𝒮 + κδ_{𝒮𝒮′}, κ ∈ ℂ. (S → S is [SL] Theorem B.)

## 1. Lemma FT in any dimension, scalar or matrix

**Lemma FT_d.** Let d ≥ 3, n ≥ 0. There is N = N(d, n) such that: if σ(x, ξ) is homogeneous of degree n in ξ ∈ ℂ^d
and reduced (degree ≤ 1 in ξ₁), F homogeneous of degree n + 1, both with analytic (or formal) coefficients, and
ξ·∇ₓσ ≡ F mod |ξ|², then for every |α| = N and every coefficient σ_i there is a constant-coefficient operator
Q_{α,i}(∂) with ∂^ασ_i = Q_{α,i}(∂)F. The smallest N is 1 + the largest degree of a polynomial conformal Killing
tensor of rank n of flat ℂ^d: N = 2n + 1 (d = 3: n ≤ 6, [AO §6]; d = 6: n ≤ 3, exact ranks over ℚ in
`../symmetry_full/out_ckt_degree_bound_r6.txt`; all n, d: Eastwood 2005, recalled, not used).

*Proof.* The system is P(∂)σ = F with P(k): 𝓡_n → 𝓡_{n+1}, σ ↦ (ξ·k)σ mod |ξ|², 𝓡_n := ℂ[ξ]_n/(|ξ|²). For every
k ∈ ℂ^d ∖ 0 the map P(k) is injective, because ℂ[ξ]/(|ξ|²) is a domain (d ≥ 3) and ξ·k ≠ 0 in it. So the ideal J
of maximal minors of the matrix P(k) vanishes only at k = 0, and by the Nullstellensatz J ⊇ (k)^N for some N. For a
maximal minor Δ_I (rows I) Cramer's rule gives adj(P_I)·P_I = Δ_I·1; hence g·1 = Q_g P for every g ∈ J, in
particular for g = k^α, |α| = N. The smallest N for which the identities hold (not the smallest power of (k) in J)
is the first degree in which coker(Pᵀ) vanishes, and that graded
piece is dual to the polynomial solutions of P(∂)σ = 0 homogeneous of that degree (a derivative of a solution is a
solution, so no solution of degree N means none of higher degree). Explicitly (Codex): d generic combinations of
the maximal minors (degree h = dim 𝓡_n) form a regular sequence, so N ≤ d(h − 1) + 1 without any classification; and
if there is no solution of degree N, the constant prolongation map on N-th derivatives has a constant left inverse,
which gives the identities at that N directly. ∎

**Corollary (matrix systems with lower-order couplings).** Let σ take values in ℂ^{a×b} and let Γ(x, ξ) be linear in
ξ with analytic coefficients, acting linearly on σ. Then ξ·∇σ + Γ[σ] ≡ F mod |ξ|² implies ∂^ασ = Q_α(∂)(F − Γ[σ]),
|α| = N, and Q_α has order N − 1: all derivatives of σ of order N are analytic combinations of derivatives of order
≤ N − 1 of σ and of F. So σ is determined by F and its (N − 1)-jet at a point, and continues analytically along
every path along which Γ and F do. (The right side now contains σ: derivatives of order N are *not* expressions in F
alone, and top-level solutions need not be polynomial; e.g. σ = 2/w3 solves the rank-0 top equation of S → Pᵉ;
Codex, `codex/INDEPENDENT_1.md` §5.1; `checks.py` 4.) The same holds for any nondegenerate ξ-quadratic form with analytic coefficients
in place of |ξ|² that is flat up to a conformal factor (change coordinates). This is the extension of Lemma FT to
the sector systems H_𝒮 = H_S·1 + c¹ + c⁰: yes, with the same N.

## 2. Proposition ST on ℝ⁶

* Σ := {q1² · q2² · (q1 − q2)² = 0} ⊂ ℂ⁶; U := ℂ⁶ ∖ Σ (H continues analytically along every path in U; there is no
  flat-form change, so ρ and w3 do not enter). U′ := {(q, r1, r2, r12) : r_i² = Q_i(q), r1r2r12 ≠ 0} → U, the (ℤ₂)³ cover; smooth affine.
  𝒪 := ℂ[U′] = ℂ[q][r1^{±1}, r2^{±1}, r12^{±1}] ⊂ 𝔽₆, closed under ∂. Γ′ := π₁(U′, x⁰).
* Reduced: S = Σ_{k ≤ n} σ_k(x, ∂), σ_k of degree k in ξ and ≤ 1 in ξ₁. HS = RH ⇔ for k = n, …, 0:
  ξ·∇σ_k ≡ F_k := 𝔏_k(σ_{k+1}, …, σ_n) mod |ξ|², F_n = 0 (𝔏_k over ℂ[V, ∂V, …] ⊂ 𝒪), plus one scalar identity.
* V_n := germs at x⁰ of reduced symmetries of order ≤ n with analytic coefficients; T_n ⊂ V_n the reduced forms of
  U(so(3))_{≤n} (coefficients in 𝒪); K_k := the polynomial solutions of ξ·∇σ ≡ 0 (conformal Killing tensors).

**Proposition ST₆.** (a) dim V_n < ∞. (b) Every element of V_n continues along every path in U; Γ′ acts linearly on
V_n. (c) The augmentation ideal of ℂ[Γ′] acts nilpotently on V_n: every nonzero Γ′-stable quotient of V_n has a
nonzero fixed vector. (d) Let S be reduced, single valued on U′, with analytic coefficients, and suppose
HS − RH = G with G over 𝒪 (R any operator; e.g. G = 0). Then S is over 𝒪.

*Proof.* (a), (b) FT_6 downward, as [SL §3]. (c) The top symbol σ_n solves ξ·∇σ_n ≡ 0, so it is a
polynomial (K_n), fixed by Γ′: (γ − 1)V_k ⊂ V_{k−1} for all k, hence I^{n+1}V_n = 0 for the augmentation ideal I.
(This replaces the integration argument of [SL]; it uses only that the K_k have trivial monodromy.) (d) Right-reduce G first (G = G′H + G_red over 𝒪; R absorbs the quotient). The hierarchy becomes
ξ·∇σ_k ≡ F_k + G_k with G_k over 𝒪; if σ_{>k} are over 𝒪, FT puts the
derivatives of order N of σ_k in 𝒪; a derivative g of order N − 1 is single valued on U′ with dg regular algebraic
and analytically exact, so g ∈ 𝒪 by **Grothendieck's comparison theorem** in degree 1 (cited, as in [SL]); descend. ∎

## 3. The new reduction: from T-valued monodromy to central primitives

V := ∪V_n is an algebra (composition, reduced), T ≅ U(so(3)) a subalgebra ([SF] Theorem 1, uniqueness), and Γ′ acts
by algebra automorphisms fixing T. By (d) and [SF] Theorem 1: **V^{Γ′} = T.**

𝒲 := {S ∈ V : γS − S ∈ T for all γ ∈ Γ′}. For S ∈ 𝒲, τ_S(γ) := γS − S is additive in γ, so
τ: 𝒲/T ↪ Hom(Γ′, T) = Hom(Γ′, ℂ) ⊗ T =: 𝖧 ⊗ T (Γ′ is finitely generated), 𝖧 = H¹(U′; ℂ) finite-dimensional; τ is a
map of T-bimodules (τ_{tS} = tτ_S, τ_{St} = τ_St), so its image is a sub-bimodule, in particular ad-stable.

**Lemma Z (centre).** Every nonzero sub-bimodule 𝓘 of 𝖧 ⊗ U(so(3)) contains a nonzero element of 𝖧 ⊗ ℂ[C],
C = L̂·L̂. *Proof.* 𝓘 is ad-stable and ad is locally finite and completely reducible; U(sl₂) = ⊕_k (ad-orbit of e^k)
⊗ ℂ[C] (Kostant), so 𝓘 contains a highest-weight vector e^kζ, 0 ≠ ζ ∈ 𝖧 ⊗ ℂ[C]. Then f^ke^kζ ∈ 𝓘, and so is its
ad-invariant part π(f^ke^k)ζ; π(f^ke^k) ∈ ℂ[C] acts on V_j by tr(f^ke^k|V_j)/dim V_j, which is positive for
2j ≥ k: π(f^ke^k) = (k!)²/(2k+1)!·∏_{s=1}^k (4C + 1 − s²) ≠ 0 (Codex, `codex/REVIEW_2.md` §3; `checks.py` 1).
𝖧 ⊗ ℂ[C] is torsion free over ℂ[C]. ∎

**Consequence.** If V_n ≠ T_n for some n, then by ST₆(c) 𝒲 ≠ T, and by Lemma Z there is S ∈ 𝒲 ∖ T with τ_S = ζ ∈ 𝖧 ⊗ ℂ[C];
expanding ζ in powers of C (f_i = C^{n_i}, keeping the nonzero coefficients),

    γS − S = Σ_{i=1}^k χ_i(γ) f_i(C)      (γ ∈ Γ′),   f_i ∈ ℂ[C] of distinct degrees,  χ_i ≠ 0 additive characters.

By Grothendieck's theorem again, χ_i is the period character of a closed ω_i ∈ 𝒪·dx; let c_i be a primitive. Then
S′ := S − Σ c_i φ_i (φ_i := the reduced form of f_i(C), over 𝒪) is single valued on U′ and
HS′ − R′H = Σ_i (∇c_i·∇ + ½Δc_i) f_i(C) is over 𝒪: by ST₆(d), S′ is over 𝒪 ⊂ 𝔽₆. So

    S ≡ S′ + Σ_i c_i f_i(C)  mod AH,    S′ over 𝒪,   dc_i ∈ 𝒪·dx,   and no c_i lies in 𝔽₆ + ℂ

(an algebraic function has finite monodromy, so its additive monodromy χ_i would vanish).

*Remark (auditor, `audit_e1p/AUDIT.md` §3; not used).* π₁(U) ≅ ℤ³ (a generic plane section is the complement of a
nodal curve; Zariski/Hamm–Lê and Deligne–Fulton, cited), so 𝖧 is spanned by dlog r1, dlog r2, dlog r12 and one could
take c_i = Σ_j a_{ij} log r_j, of trivial character; the term c⁰_{1,χ} in the proof of E1′ would then be absent.

## 4. Lemma E1′

**Lemma E1′.** Z₁λ ≠ 0. Let S = S′ + Σ_{i=1}^k c_i f_i(C) with S′ a differential operator over 𝔽₆, dc_i ∈ 𝒪·dx,
f_i ∈ ℂ[C] nonzero of degrees n₁ > … > n_k. If HS = RH, then every c_i ∈ 𝔽₆ + ℂ; hence S = AH + P(L̂).

**Lemma F (free transport; Codex).** If a(q, p) is a polynomial in p with coefficients analytic near a point and
Da ≡ 0 mod (T − E), then the reduced form of a has polynomial coefficients (any E). *Proof.* Order the reduced form
by p-degree: the top part is a conformal Killing tensor, each lower part solves the same equation with forcing
built from the higher ones (Da_j = m_{j−1}T − E·m_{j+1}); FT_6 downward. ∎

*Proof of E1′.* Induction on k (k = 0: [SF] Theorem 1); it suffices to show c₁ ∈ 𝔽₆ + ℂ, since then c₁f₁(C) is
absorbed in S′ and in a trivial symmetry. 𝒪 is ℤ-graded by homogeneity (the relations r_i² = Q_i are homogeneous), so
ω_i := dc_i is a *finite* sum of homogeneous closed forms ω_i^{(j)}; for j ≠ −1, ω_i^{(j)} = d(ι_Eul ω_i^{(j)}/(j + 1))
with primitive in 𝒪; for j = −1, ω_i^{(−1)} = dc_i⁰ with c_i⁰ a local analytic function, and **ι_Eul ω_i^{(−1)} = Eul c_i⁰
is a constant**, possibly nonzero (log r1). So c_i = g_i + c_i⁰ + κ_i with g_i ∈ 𝒪 (Codex): absorb g_i, κ_i; now
c_i = c_i⁰. It enters only through dc_i⁰: HS = RH is the identity over 𝔽₆

    HS′ − R′H = Σ_i (∇c_i·∇ + ½Δc_i) f_i(C),      R′ := R − Σ_i c_i f_i(C),

whose right side has top degree e₁ − 1 and symbol i(Dc₁)P₁(L) there (e_i := 2n_i, P_i := (L·L)^{n_i} the top symbol of
f_i(C), not divisible by T − E). So the graded equations of [SF §2] hold with c_i carried at degree 0 and
differentiated by the rule dc_i = ω_i^{(−1)} (as in §8 for E1ˢ). Work with reduced forms (c_i on the left:
red(c_if_i(C)) = c_i·red f_i(C)); D₀ := the top degree of the reduced S (for D₀ > e₁: of the reduced S′).

* *D₀ > e₁.* s⁰ ∈ 𝔽₆[ξ]. Steps A and B1 of [SF §2] use s⁰ and the component of s¹ of the single character χ = χ₁ (odd
  in r1, even in r2, r12, ρ, w3; resp. χ₁₂); s¹ contains c₁ only if D₀ − 1 = e₁, as c₁P₁(L). Let c_{1,χ} be the
  primitive of the χ-component of dc₁ **chosen odd in r1 (no additive constant)**. The term c_{1,χ}P₁(L) changes
  neither the residue of B1 — on a shell line the residue of dc_{1,χ} at infinity is ∓(ι_Eul ω^{(−1)}_{1,χ})(p), the
  χ-component of a constant, zero (the direction p of a generic shell line is off the poles Q₁Q₂Q₁₂ = 0 of 𝒪, also
  for E = 0; for forms with poles on ρ = 0 see Codex, `codex/INDEPENDENT_1.md` §3.2) — nor the uniqueness in B2:
  δ := s¹₁ − kV₁ − Φ = r1·A + c_{1,χ}P₁(L) (Φ the explicit solution of [SF §2], A rational) has Dδ ≡ 0. With B(p, L)
  raised to a power clearing the denominators of k and of u = ∂f/∂p1, a := B·(ℓ1·ℓ1)·δ is polynomial in p and flow
  invariant, so by Lemma F its reduced coefficients are polynomials in q. Since B(ℓ1·ℓ1)P₁(L) ∉ (T − E), one
  coefficient reads r1α + c_{1,χ}β = γ with α ∈ ℂ(q), β ≠ 0 and γ polynomials: c_{1,χ} ∈ ℂ(q)(r1), odd in r1. Then δ
  is r1 × rational and flow invariant: δ = 0 as in [SF]. The regularity argument of B2 then applies verbatim (same
  irreducible divisor {ℓ1·ℓ1 = 0} of the shell, both null planes of a generic fibre, conditions a, π·π, L·p2 ≠ 0,
  resp. |v|², L·(p1 + p2) ≠ 0; [SF §2], audited in `../symmetry_full/audit_thm1/`). So s⁰ ≡ P(L); subtract P(L̂) (this
  changes S′ only); D₀ drops. After finitely many steps D₀ ≤ e₁.
* *D₀ ≤ e₁.* The degree-e₁ part of the reduced S has symbol a + c₁·P₁(L) mod (T − E), a ∈ 𝔽₆[ξ] (a = −c₁P₁ if
  D₀ < e₁), and D(a + c₁P₁) ≡ 0 mod (T − E) (trivially if D₀ < e₁). By Lemma F it is polynomial in q; one
  coefficient reads α + c₁β = γ with β ≠ 0: c₁ ∈ 𝔽₆. ∎

## 5. Proofs of the theorems

**Theorem 1′.** If V_n ≠ T_n, §3 gives S = S′ + Σc_if_i(C) with no c_i ∈ 𝔽₆ + ℂ, contradicting E1′. So V_n = T_n for
all n: the remainder of S on right division by H, minus an element of T_n, vanishes near x⁰. ∎

**Theorem A′.** On a branch away from the poles the coefficients are analytic germs; Theorem 1′ gives S = AH + P(L̂)
there, and right division by H stays in 𝔽₆[c]. (No Ostrowski–Kolchin, no shifts.) ∎

## 6. Part 2: Theorem 2′ (sector intertwiners). Setting and the planar reduction

Notation of [SF §3]: sectors 𝒮 (spin j), 𝒮′ (spin j′); Y, Y′ the *full* (2j+1)-, (2j′+1)-frames of polynomial
covariants (both parities), row index in a weight basis for the rotations about e_z; I, I′ the inclusions of the
parity blocks of 𝒮, 𝒮′; H_𝒮 = H_S·1 + c¹ + c⁰; C = {L = 0}; D the free flow on C; T = ½|p|². Triangle space is taken
in the flat coordinates w of [SL §1] (w = (x − y, 2z, w3), |w| = ρ²; x = r1², y = r2², z = q1·q2), with U, U′, Γ′,
𝒪 = ℂ[U′] as in [SL §1]: U′ is the finite étale cover of U on which |w|, r1, r2, r12 are single valued, smooth affine,
with function field ℂ(r1, r2, r12, w3) ⊂ 𝔽 (ρ is not adjoined and not needed); on U′ the functions w3, |w|, x, y,
r12² are units. 𝒪 is ℤ-graded by homogeneity (r_i: degree 1; w, |w|, w3: 2). The sector operators are regular on U′
for every j: on planar configurations det Y = const·w3^{j(j+1)} (natural block Sym^j(g), unnatural block
(q1∧q2)·Sym^{j−1}(g), g = (z₁ z̄₁; z₂ z̄₂), det g = −iw3; `audit_thm2p/AUDIT.md` B5), so Y⁻¹ and c¹ = −iY⁻¹DY have
poles on w3 = 0 only, and the flat-form change introduces only units.

**Order hierarchy.** D = Σ_{k ≤ n} σ_k reduced (degree ≤ 1 in one momentum), σ_k the N′ × N matrix of order-k symbols.
The order-(k+1) part of H_𝒮′D = RH_𝒮 is, for k = n, …, 0 (as [SL] (3.1), with the couplings),

    𝔻σ_k := Dσ_k + i(c¹_{𝒮′}σ_k − σ_kc¹_𝒮) ≡ F_k(σ_{k+1}, …, σ_n)   mod T,      F_n = 0,

F_k linear differential over 𝒪 (D: the flow of T on T*(triangle space); V, E, c⁰ and the reductions are in F_k).
Put λ_k := Y′I′σ_kIᵀY⁻¹ (σ extended by zero to the other parity blocks): a (2j′+1) × (2j+1) matrix of functions on
C, polynomial of degree k in the momenta along C. Since DY = iYc¹ and D(Y⁻¹) = −ic¹Y⁻¹ ([SF §3]; c¹ is block
diagonal in parity), Y′I′(𝔻σ)IᵀY⁻¹ = Dλ: the frames absorb the couplings, and

    D λ_k ≡ Φ_k := Y′I′F_kIᵀY⁻¹   mod T, on C.                                                (6.1)

Here and in (6.2) "mod T" is the homogeneous quotient (the null cone T = 0 of C), not mod (T − E).
K_k(𝒮 → 𝒮′) := the local analytic solutions σ of (6.1) with Φ = 0 (twisted conformal Killing symbols of rank k).

**Covariance and weights.** σ depends on (r, ξ) only ⇔ λ(gq, gp) = D′(g)λ(q, p)D(g)⁻¹, and every point of C over U
is conjugate to one in the plane ⊥ e_z; so λ, hence σ, is read off on that single plane, where (w, ξ_w) are local
coordinates of T*(triangle space) and w3 = 2q1∧q2 is the signed area. There the natural covariants have weights
m ≡ j, the unnatural ones m ≡ j − 1 (mod 2): the parity projector YIIᵀY⁻¹ is diagonal 0/1, the nonzero entries of λ
are λ_{m′m}, (m′, m) ∈ M(𝒮′) × M(𝒮) (the weights of the two blocks), and λ_{m′m} has weight m′ − m under in-plane
rotations. (The in-plane flip maps w3 ↦ −w3, a germ to a germ elsewhere: no constraint on local solutions.)

**Planar dictionary (Hopf/Kustaanheimo–Stiefel).** Planar q = (z₁, z̄₁, z₂, z̄₂), z_i = q_{ix} + iq_{iy} and z̄_i independent
complex variables; C ∩ plane = {J = 0}, J = q1∧p1 + q2∧p2 the generator of in-plane rotations; q ↦ w is the quotient
map, with (∂w/∂q)(∂w/∂q)ᵀ = 4|w|·1. For |w| = q·q ≠ 0 the fibre {p : J(q, p) = 0} is identified linearly with
ξ_w-space by p = (∂w/∂q)ᵀξ_w, ξ_w = (∂w/∂q)p/(4|w|), and (a) ½|p|² = 2|w|·|ξ_w|² on J = 0; (b) analytic functions of
weight 0 on {J = 0}, polynomial of degree k along the fibres, are the functions μ(w, ξ_w) polynomial of degree k in
ξ_w (coefficients local functions on U′; the invariant field of the planar rotations is ℂ(w, |w|) = ℂ(x, y, z, w3));
(c) on them Dμ = {2|w||ξ_w|², μ} = 4|w|ξ_w·∇_wμ − 2|ξ_w|²∇|w|·∂_ξμ, so

    D μ ≡ Φ  mod T      ⇔      ξ_w·∇_w μ ≡ Φ/(4|w|)   mod |ξ_w|²                               (6.2)

(`ktop.py` 1, `audit_thm2p/a_dictionary.py`). The complex momenta θ₊ := p_{1x} + ip_{1y}, θ₋ := p_{1x} − ip_{1y} have
weights ±1 and Dθ_± = 0.

**Lemma P (weights removed).** Let λ be an analytic germ of weight m on {J = 0}, polynomial of degree k along the
fibres, with Dλ ≡ Φ mod T. Then μ := the reduced form mod |ξ_w|² of λ·θ^{|m|} (θ = θ₋ if m > 0, θ₊ if m < 0) has
weight 0, degree k + |m|, and ξ_w·∇_wμ ≡ Φθ^{|m|}/(4|w|) mod |ξ_w|²: a flat scalar equation of [SL] Lemma FT.
Conversely λ is recovered from μ: on the null cone ξ₁ = ab, ξ₂ − iξ₃ = a², ξ₂ + iξ₃ = −b² (reduced polynomials of
degree n ↔ binary forms of degree 2n), θ₊ = 2a(bz₁ + az₂), θ₋ = 2b(az̄₁ − bz̄₂): nonzero binary forms at every point
over U, so multiplication by θ^{|m|} is injective on reduced symbols there; and a, b, bz₁ + az₂, az̄₁ − bz̄₂ are
primes of ℂ[q, a, b], so if μ is polynomial in q and divisible by θ^{|m|} over ℂ(q), the quotient is polynomial in q
(the auditor's form, `audit_thm2p/AUDIT.md` B3).

## 7. Lemma T, unipotency, fixed ⇒ algebraic

**Lemma T.** (i) Every element of K_k(𝒮 → 𝒮′) has coefficients (in the momenta ξ_w, or those dual to x, y, z) in
k₀ ∩ 𝒪, k₀ := ℂ(x, y, z, w3) (in the momenta dual to r: in ℂ(r1, r2, r12, w3) ∩ 𝒪). (ii) Let σ_k be analytic and single valued on U′ and solve 𝔻σ_k ≡ F mod T with F over 𝒪
(e.g. F = F_k with σ_{k+1}, …, σ_n over 𝒪). Then σ_k is over 𝒪.

*Proof.* (i) Let σ ∈ K_k, λ = Y′I′σIᵀY⁻¹ on planar configurations. By Lemma P, μ_{m′m} := red(λ_{m′m}θ^{|m′−m|}) solves
ξ_w·∇_wμ ≡ 0 mod |ξ_w|²: a conformal Killing tensor of flat ℂ³_w, with coefficients polynomial in w ([SL] Lemma
FT). Dividing back (Lemma P), λ_{m′m} is polynomial in the planar Cartesian coordinates; σ = (Y′I′)⁺λ(YI) has weight
0, so its coefficients are polynomials in the planar invariants divided by a power of w3 (det Y); reduction in the
chosen momenta divides by units of 𝒪 only.
(ii) Put μ_{m′m} := red(Σ_{l,i} B^{m′m}_{li}σ_{k,li}), B^{m′m}_{li} := (Y′I′)_{m′l}(IᵀY⁻¹)_{im}θ^{|m′−m|}:
of weight 0, polynomial in ξ_w, with coefficients in k₀ ∩ 𝒪. So μ is single valued analytic on U′ and solves the
flat equation (6.2) with right side over 𝒪 (the same invariant operation applied to F, times the unit 1/(4|w|)). As
in the proof of [SL] Proposition ST (d): for each coefficient u of μ, FT gives ∂^αu = Q_α(∂)(right side) ∈ 𝒪 for
|α| = N; a derivative of order N − 1 is single valued on U′ with regular algebraic, analytically exact differential,
hence in 𝒪 by Grothendieck's comparison theorem in degree 1; descend: μ is over 𝒪. Dividing back: the map
M: (reduced coefficients of σ_k) ↦ (reduced coefficients of all μ_{m′m}) has entries in k₀ and is injective over
ℂ(q) (Lemma P, invertibility of the frames), hence over k₀, so it has a left inverse M⁺ over k₀; σ_k = M⁺μ has
coefficients in k₀·𝒪 ⊂ Frac 𝒪, and being analytic on the smooth (normal) affine U′ they are in 𝒪. ∎

**Proposition ST for sectors.** V_n(𝒮 → 𝒮′) := germs of reduced analytic intertwiners of order ≤ n. (a) dim V_n < ∞;
(b) continuation along all paths in U (§1, Corollary); (c) (γ − 1)V_k ⊂ V_{k−1} for γ ∈ Γ′ (the top symbol lies in K_k,
which is over 𝒪 by Lemma T (i), hence fixed), so every nonzero Γ′-stable quotient has a nonzero fixed vector;
(d) if D is reduced, analytic and single valued on U′ and H_𝒮′D − RH_𝒮 = G with G over 𝒪 (e.g. G = 0; R arbitrary),
then D is over 𝒪 (right-reduce G; Lemma T (ii) downward in k).

**Different sectors.** A Γ′-fixed element of V_n(𝒮 → 𝒮′) is over 𝒪 ⊂ 𝔽, hence zero (as a reduced operator) by [SF]
Theorem 2; by (c), V_n(𝒮 → 𝒮′) = 0 for 𝒮 ≠ 𝒮′.

## 8. Same sector: the additive extension

For 𝒮 = 𝒮′: V_n^{Γ′} = ℂ·1 ([SF] Theorem 2). If V_n ≠ ℂ·1, (c) gives D ∈ V_n ∖ ℂ·1 with γD − D = χ(γ)·1, χ ≠ 0 an additive
character. Take a closed ω ∈ 𝒪·dw with periods χ (Grothendieck) and a primitive c; D′ := D − c·1 is single valued,
and H_𝒮D′ − (R − c·1)H_𝒮 = −[H_𝒮, c·1] is over 𝒪 (it contains only derivatives of c); by (d) D′ is over 𝒪. So
D = D′ + c·1, and c ∉ 𝔽 + ℂ (finite monodromy would force χ = 0). This contradicts:

**Lemma E1ˢ.** Z₁λ ≠ 0. Let D = D′ + c·1 with D′ over 𝔽, c a function on triangle space with dc ∈ 𝒪·dw. If
H_𝒮D = RH_𝒮, then c ∈ 𝔽 + ℂ (and then D = AH_𝒮 + κ·1 by [SF] Theorem 2).

*Proof.* 𝒪 is graded, so dc is a finite sum of homogeneous closed forms and c = g + c⁰ + κ with g ∈ 𝒪, κ ∈ ℂ and dc⁰
the component whose coefficients in a degree-one coordinate basis (dr_i) have degree −1 (as in §4; Eul c⁰ is a
constant, possibly nonzero); absorb g and κ. It suffices to show that c⁰ is algebraic over 𝔽 (then c⁰ ∈ 𝔽 + ℂ:
differentiate its minimal polynomial). R = R′ + c·1 with R′ over 𝔽 (right division of H_𝒮D′ + [H_𝒮, c] by H_𝒮). Fix
μ with P_{μμ}(e_z) = 1, P = P(n̂) := YIIᵀY⁻¹ the projector on the parity block of 𝒮 (rational, of degree 0, DP = 0 on
C, diagonal 0/1 on planar configurations), and pass to the row Sᵢ = Σ_l (YI)_{μl}D_{li}, which satisfies the
hypothesis of [SF §3] with R_k = Σ_l (YI)_{μl}R_{lk}. In the notation there λ = λ′ + c⁰P_μ with λ′ over 𝔽₆; c⁰ is
carried as a scalar of degree 0 and enters the graded equations only through dc⁰, and ρ¹ − s¹ is free of it. Let D₀
be the top degree (shifted grading) of the reduced row, if it has one.

* *Parity ([SL §4]).* A homogeneous character component of 𝔽 has degree ≡ #{r1, r2, r12, ρ in which it is odd} mod 2;
  in the basis d(r_i²) the coefficients of dc⁰ have degree −2. So the components of dc⁰ odd in r1 only, or in r12
  only (either w3-parity), vanish; P and Y carry only the trivial and w3 characters.
* *D₀ > 0.* s⁰ is over 𝔽₆, and c⁰ can enter Steps A and B1 of [SF §3] only when D₀ = 1, through the χ₁- and
  χ₁₂-components of the degree-0 part s¹ in (★) — which vanish. So A and B1 run unchanged and give λ⁰ ≡ f(p) on
  C ∩ shell; this is homogeneous of degree 0 ≠ D₀ in q, so s⁰ ∈ (T − E), s⁰ = 0. Contradiction. (B2 is not needed.)
* *D₀ = 0.* λ⁰ = a + c⁰P_μ with a over 𝔽₆, and Dλ⁰ ≡ 0 mod (T − E) on C. On planar configurations the entry λ⁰_{μμ}
  has weight 0: a_{μμ} + c⁰ is a function of (w, ξ_w), a_{μμ} over 𝔽, constant along the orbits of the true shell
  T = E. This is [SL] Lemma E1, case (ii). E ≠ 0: fix planar q⁰; on the slice {L(q⁰, q) = 0}, which maps locally
  biholomorphically and algebraically to triangle space, the free orbit with p = (q − q⁰)(E/T(q − q⁰))^{1/2} gives
  c⁰(q) = c⁰(q⁰) + a_{μμ}(q⁰, p) − a_{μμ}(q, p): algebraic. E = 0: the part of degree 1 in the momenta is
  D(a₀ + c⁰) = 0 for the momentum-free part a₀, i.e. d(a₀ + c⁰) = 0.
* *D₀ < 0, or no top degree.* The degree-0 part of the row vanishes: a + c⁰(YI)_μ = 0 with a over 𝔽₆, and
  (YI)_μ ≠ 0: c⁰ is algebraic. ∎

(Codex's independent proof of the same lemma, `codex/INDEPENDENT_3.md` §6, treats E = 0 by a free line in the plane
and closes by the zero-expansion argument instead of the finite grading of 𝒪.)

**Theorem 2′.** Let Z₁ ≠ 0, λ ≠ 0, Z₂, E ∈ ℂ; 𝒮, 𝒮′ fixed-(L, parity) sectors (any integer spins; nonempty), H_𝒮, H_𝒮′
their reduced operators in the coordinates r = (r1, r2, r12). Let D be a matrix of differential operators of finite
order whose coefficients are analytic near a point r⁰ of (complexified) triangle space with r1 r2 r12 w3 ≠ 0 (a
nondegenerate triangle), and H_𝒮′D = RH_𝒮 near r⁰. Then D = A·H_𝒮 + κ·δ_{𝒮𝒮′}, κ ∈ ℂ, A analytic.
*Proof.* At a point of U near r⁰ (r⁰ itself may have ρ = 0 in the complex domain): §7 for 𝒮 ≠ 𝒮′; §8 for 𝒮 = 𝒮′
(V_n = ℂ·1). In the coordinates r the ∂²_{r1}-coefficient of H_𝒮 is −½·1, so the remainder of D − κδ on right
division by H_𝒮 is analytic near r⁰; it vanishes on an open set. ∎

## 9. Checks

Part 1: `checks.py` → `out_checks.txt` (exact): (1) Lemma Z: tr(f^ke^k|V_j)/dim V_j > 0 for 2j ≥ k, k ≤ 6; (2) ι_Eul
of a closed form of degree −1 is constant, zero in a nontrivial character, and the r1-odd primitive
log((x₁ + r1)/√(x₂² + x₃²)) ∉ 𝔽₆ has zero residue at infinity on a free line (an 𝔽₆-form, not an 𝒪-form:
illustration only; Codex's `codex/review2_checks.py` tests an 𝒪-form on a null direction); (3) Lemma F in the
trivial case of functions of q alone (not a test of the lemma); (4) σ = (xy − z²)^{−1/2} solves the rank-0 top
equation of S → Pᵉ and is not an intertwiner. Codex: `codex/check_independent_1.py`. FT in d = 6:
`../symmetry_full/ckt_degree_bound_r6.py` (n ≤ 3). Independent of the proofs, [SF §5] and `../symmetry_full/audit/`
give exact bounds at low order for analytic coefficients: Theorem 1′ for orders ≤ 3, Theorem 2′ for orders ≤ 3 and
all pairs among S, P°, Pᵉ, Dᵉ, D°, at the sampled couplings (resting on unreviewed matrix builders and rank code).

Part 2: three independent sets of scripts — `ktop.py` → `out_ktop.txt`; Codex, `codex/top3_independent.py`,
`codex/ks3_checks.py`; the auditor, `audit_thm2p/*.py` — verify the planar/KS dictionary symbolically
(|p|² = 4|w||ξ_w|² on J = 0; D = {2|w||ξ_w|², ·}; g(ξ, ξ) = 4|w||ξ_w|²; the spinor factorisation of θ_±; DY = Y·C(ξ)
with C constant in (x, y, z), j ≤ 3) and compute dim K_k(𝒮 → 𝒮′) from the twisted top-order equation in (x, y, z),
no structure assumed, against the weight rule that §6 gives (top symbols, not Coulomb intertwiners):

    dim K_k(𝒮 → 𝒮′) = Σ_{(m′, m) ∈ M(𝒮′) × M(𝒮)} d_k(|m′ − m|),      d_k(m) := dim of the weight-m planar space,

M(S) = {0}, M(P°) = {±1}, M(Pᵉ) = {0}, M(Dᵉ) = {0, ±2}, M(D°) = {±1}, M(F°) = {±1, ±3}.

| pair | k = 0 | k = 1 | k = 2 |
|---|---|---|---|
| S → S, S → Pᵉ, Pᵉ → Pᵉ | 1 | 10 | 35 |
| S → P°, P° ↔ Pᵉ, S → D° | 0 | 8 | 40 |
| P° → P° | 2 | 22 | 90 † |
| S → Dᵉ | 1 | 12 | 55 † |
| P° → Dᵉ; S → F° | 0; 0 | 16; 8 | 88 †; 48 † |
| Dᵉ → Dᵉ; P° → F° | 3; 2 | 34; 24 | – |

Every entry equals the weight rule with d_k(0) = 1, 10, 35, d_k(1) = 0, 4, 20, d_k(2) = 0, 1, 10, d_k(3) = 0, 0, 4,
d_k(4) = 0, 0, 1; observed d_k(m) = C(2k − m + 3, 3), 0 for m > 2k (not proved, not needed). Rigor: the auditor's
counts (`audit_thm2p/out_c_sector_count.txt`) are exact over ℚ except those marked †, where k = 2 is a difference of
ranks mod p = 2⁶¹ − 1 (evidence); for the first four rows `out_ktop.txt` gives upper bounds over ℚ (k = 0 and the
weight-0 pairs at k = 1 exact over ℚ, otherwise mod p with a full-column-rank high block) and explicit solutions
attaining them, verified symbolically for k ≤ 1 and at exact rational points for k = 2; Codex's suite has exact
ranks over ℚ and explicit conserved symbols for S → P°, S → Pᵉ, P° → P°, Pᵉ → Pᵉ, S → Dᵉ. All use finite type with
N = 2k + 1 in d = 3 (certified for rank ≤ 6, [AO §6]) to read jets as dimensions. k = 3: only the weight-0 pairs (84).
The dimensions are not needed for the proof.

## 10. Status

| statement | status |
|---|---|
| Lemma FT_d, all d ≥ 3, all n, some N (explicit N ≤ d(h − 1) + 1) | proved |
| N = 2n + 1 | certified by exact ranks for d = 6, n ≤ 3; all n by Eastwood's classification (cited; not needed for the theorems) |
| matrix systems with first-order couplings: finite type (jets of order N − 1 determine σ) | proved; the "expression in F alone" form is false there |
| Proposition ST₆ (a)–(d) | proved; (d) uses Grothendieck's comparison theorem in degree 1 (cited) |
| §3 reduction (Lemma Z, central primitives) | proved; uses Kostant's U = Harm ⊗ Z for sl₂ (cited) |
| Lemma F, Lemma E1′ | proved (written proofs; E1′ reuses steps A, B1, B2 of [SF]); Codex's independent Lemma E_T proves the non-central statement by a different route |
| Theorem 1′ (ℝ⁶, analytic coefficients, any order, Z₁λ ≠ 0, all E) | proved, conditional on [SF] Theorem 1 (whose proof it reuses step by step) and the two cited theorems; Codex co-signs; independently audited (`audit_e1p/AUDIT.md`: Theorems 1′, A′, Lemma E1′ hold as stated, six corrections to the text, all applied). The audit took on trust [SF] Theorem 1 and the internals of its Steps A, B1, B2, the grading of 𝔽₆, Grothendieck, Kostant; it did not test E1′ above order 1 by computation, nor check `checks.py`, `ktop*.py`, Codex's scripts, or Part 2 beyond the §1 Corollary |
| Theorem A′ | proved (corollary of 1′) |
| §6 planar/KS dictionary, Lemma P | proved; identities verified symbolically three times (`ktop.py`, Codex, auditor) |
| Lemma T (i), (ii); Proposition ST for sectors | proved (written), reducing to [SL] Lemma FT and the proof of ST (d) (Grothendieck, cited) |
| Lemma E1ˢ (same sector) | proved (written); reuses Steps A, B1 of [SF §3] and [SL] Lemma E1 (ii) |
| Theorem 2′ (all sector pairs, all orders, analytic coefficients) | proved (written proof, §6–§8), conditional on [SF] Theorem 2 and [SL]. Codex: independent proof by the same route (`codex/INDEPENDENT_3.md`), co-sign of this text with 19 corrections (`codex/REVIEW_4.md`), all applied. Independent audit (`audit_thm2p/AUDIT.md`): holds as stated, 8 corrections, all applied. The audit took on trust [SF] Theorem 2 and the internals of Steps A, B1 of [SF §3], [SL] Lemma FT, ST and E1 (ii), Grothendieck's theorem, N = 2k + 1; it did not check Part 1 beyond the §1 Corollary, `ktop*.py` and Codex's scripts, the lower-order terms F_k beyond "linear over 𝒪", any inhomogeneous descent numerically, anything above k = 2 or j = 3 |
| dim K_k, k ≤ 2 | by computation, three independent builders; exact over ℚ except the entries marked † in §9 (mod p, evidence); agree with the weight rule |

Not machine-checked. Collaboration: `COLLAB.md`, `codex/INDEPENDENT_1.md` (independent port, before reading this
file), `codex/REVIEW_2.md`, `codex/INDEPENDENT_3.md` and `codex/REVIEW_4.md` (Part 2), `audit_thm2p/` (independent audit of Part 2), `audit_e1p/` (independent audit of Part 1). No error was found in `../symmetry_full` during the port; one remark: its Theorem 1 is
used here only through 𝒪 = ℂ[q][r1^{±1}, r2^{±1}, r12^{±1}] ⊂ 𝔽₆ and through its proof steps A, B1, B2. [SF] Theorem 1
has since been audited independently (`../symmetry_full/audit_thm1/AUDIT.md`: holds; nothing found affects
Lemma E1′, which that audit read but did not audit).
