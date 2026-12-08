# Corrections to README Part 2 (§6–§10) — RESOLVED 2026-12-06

All items below (A 1–19, B, C) and the eight corrections of `audit_thm2p/AUDIT.md` §C were applied to README §6–§10 in
one reconciliation pass; none declined. Kept as a record of what was changed and why.

(Original heading: pending corrections, README frozen for the audit.)

Source: Codex's attack on the text, `codex/REVIEW_4.md` (verdict: co-sign with corrections; theorem accepted, the
text not yet complete as written), and the dimension check `out_ktop.txt`. "View" = Claude's position on each item.
None of the items changes the statement of Theorem 2′ or the route; all are repairs of wording or missing lines.

## A. From Codex REVIEW_4

| # | where | objection | view |
|---|---|---|---|
| 1 | §6, "U, U′, Γ′, 𝒪 exactly as in [SL §1]: … function field 𝔽" | [SL] says "function field ⊂ 𝔽"; its cover makes |w|, r1, r2, r12 single valued, field K = ℂ(r1, r2, r12, w3); ρ is not adjoined. Either work with K ⊂ 𝔽 throughout or adjoin ρ explicitly (still finite étale, smooth affine). | Agree. Fix: use the [SL] cover with field K ⊂ 𝔽 (nothing in Part 2 needs ρ); say "function field contained in 𝔽". |
| 2 | §6, same sentence | That the [SL] divisors suffice for the sector systems must be justified: on U, N, |w|, x, y, r12² are units; the frame Y is nonsingular for N ≠ 0 (all spins) so Y⁻¹ is regular; c¹, c⁰ and the flat-form change have only these denominators. | Agree; add two lines (or define U as the principal open set where also det Y ≠ 0, homogeneous). |
| 3 | §6, "λ_k := Y′σ_kY⁻¹, a (2j′+1) × (2j+1) matrix" | For fixed parities σ is N′ × N and Y is the square both-parity frame: the product needs the zero extension λ = Y′I′σIᵀY⁻¹. With D(Y⁻¹) = −ic¹Y⁻¹ the identity (6.1) then holds, sign included. | Agree; add the inclusions I, I′ (the text of §8 already uses I for the projector). |
| 4 | §6 planar dictionary, "For q ≠ 0 the fibre …" | Over ℂ the condition is q·q = |w| ≠ 0, not q ≠ 0 (q = (1, 0, 0, i): rank dw/dq = 2). Add ξ = (dw/dq)p/(4|w|). The invariant field is ℂ(w, |w|), not ℂ(w). | Agree: false as written over ℂ, harmless (|w| ≠ 0 on U). Fix the sentence. |
| 5 | (6.2) | State at (6.2) that "mod T" is the homogeneous quotient (T = 0), not mod (T − E); display Dμ = 4|w|ξ·∂_wμ − 2|ξ|²∂|w|·∂_ξμ. | Agree (the text says it only later, in §8). |
| 6 | Lemma P, forward | Before invoking FT replace the product λθ^{|m|} by its flat reduced representative: FT controls classes mod |ξ_w|²; f(w)|ξ|² is a solution with non-polynomial f. | Agree; one clause ("μ := the reduced form of λθ^{|m|}"), also in Lemma T (i), (ii). |
| 7 | Lemma P, converse | "θ ≠ 0 on it" must read "θ is not identically zero in the quotient (a domain)"; the matrix is rational in q (not necessarily polynomial); a maximal minor gives the left inverse; the converse recovers the given λ, it does not say every flat CKT is divisible. | Agree; wording. |
| 8 | Lemma T (i), "no pole there" | The inference is right but needs the regularity of the sector hierarchy on U (item 2) and "on U′" for multivalued coefficients. | Agree; follows from item 2. |
| 9 | Lemma T (ii), "B … rational in w and regular on U" | B is over ℂ(w, |w|), e.g. z₁θ₋ = (|w| + w₁)ξ₁ + (w₂ − iw₃)(ξ₂ + iξ₃); the statement needed is "the coefficients of B in ξ_w lie in 𝒪". "Any right side over 𝒪" must refer to the σ-equation (a charged entry of Φ is not a base function). | Agree; wording (|w| ∈ 𝒪 anyway). |
| 10 | Lemma T (ii), "By [SL] Proposition ST (d) … verbatim" | ST (d) is stated for reduced symmetries; cite its *proof* and write the line: for each coefficient u of red μ, ∂^αu = Q_αG ∈ 𝒪 for \|α\| = N; descend by the zero-period argument. | Agree; replace the citation by the two lines. |
| 11 | Lemma T (ii), "over 𝔽 and analytic on smooth affine U′, hence over 𝒪" | Valid once Frac 𝒪 is the field in which σ was recovered (item 1): rational + no divisorial pole + normality. | Agree; settled by item 1. |
| 12 | §8, construction of D′ | Accepted as a legitimate replacement of Codex's trace argument; write R′ = R − c·1 and the identity H(D − c) − (R − c)H = −[H, c]. | Agree; add the formula. |
| 13 | Lemma E1ˢ, grading | State the degrees (r_i, ρ: 1; w, |w|, N: 2); in the dw basis the remaining form has coefficients of degree −2; "ω^{(−1)}" refers to a degree-one coordinate basis. D′ may still have an infinite expansion; only its top degree is used. | Agree; convention to be stated. |
| 14 | Lemma E1ˢ, parity bullet | The conclusion is about dc⁰ (project the differential; a multivalued primitive has no character decomposition a priori); Eul c⁰ may be a nonzero constant until algebraicity is proved. | Agree; reword "c⁰ has no part" as "dc⁰ has no component". |
| 15 | Lemma E1ˢ, D₀ = 0, "join w⁰ to w by a shell orbit" | The orbit is the lifted one: fix planar q⁰, the slice L(q⁰, q) = 0, p = (q − q⁰)(E/T(q − q⁰))^{1/2}; its projection to w is not a straight line. The E = 0 degree argument is valid as written. | Agree; quote the [SL] construction explicitly instead of "join w⁰ to w". |
| 16 | Lemma E1ˢ, D₀ < 0 | Use the selected row Y_μI; treat the zero row (no top degree) by the same degree-0 identity. | Agree; minor. |
| 17 | Theorem 2′, base point | The hypothesis need not include ρ ≠ 0; the proof (generic nearby point, then right division in r coordinates with leading coefficient −½) already covers it; say that the division is in r coordinates. | Agree; one clause. No change of hypothesis needed. |
| 18 | §9 table and wording | The extra pairs (P° ↔ Pᵉ, S → D°) were not separate runs of Codex's builder; "high block of full column rank" is a finite-truncation statement, finite type comes from the symbol argument; the table counts top symbols, not Coulomb intertwiners. | Agree; adjust wording. `out_ktop.txt` now contains those pairs as separate runs of Claude's builder. |
| 19 | §10 status rows, verdict | "proved (written)" for Lemma T / ST and Theorem 2′ should read "proved, with the corrections of codex/REVIEW_4.md pending"; cite the review. | Agree. |

Declined: none. No objection of Codex is, in my view, wrong; items 1, 3, 4 are literal errors in the text, the rest
are missing lines or conventions.

## B. From the dimension check (`ktop.py` → `out_ktop.txt`, final)

* **No mismatch.** Equation side (twisted top-order system, no structure assumed; upper bounds over ℚ) = prediction
  (weight decomposition) = rank of explicitly verified solutions, for all nine pairs S → S, S → P°, S → Pᵉ, P° → P°,
  Pᵉ → Pᵉ, P° → Pᵉ, Pᵉ → P°, S → Dᵉ, S → D° and k = 0, 1, 2; for k = 3 the equation side was run only for the
  weight-0 pairs (S → S, S → Pᵉ, Pᵉ → Pᵉ: 84 = prediction); the other k = 3 predictions (112, 238, 154) are not
  compared.
* **Closed form found by the check (not in the README, not needed for the proof):** the weight-m planar space is
  L′^m·Sym^{2k−m}(A, B, Ω₁, Ω₂) in twistor coordinates of the null cone, of dimension C(2k − |m| + 3, 3), zero for
  |m| > 2k (verified by exact ranks for k ≤ 3, m ≤ 4; an argument is sketched in the output, not written as a proof).
  The README's d_k(1) = 0, 4, 20 and d_k(2) = 0, 1, 10 agree with it.
* **Two remarks that bear on the text:** (i) θ restricted to the null cone is not a perfect square; it is a constant
  spinor times a q-dependent one (irrelevant to the proof). (ii) There is no reflection constraint on local
  solutions: the in-plane flip maps w3 ↦ −w3, i.e. a germ to a germ at another point; the README says the reflection
  relation is "not needed", which is right, but dim K_k is the sum over all weight pairs with no reflection cut —
  worth one clause in §6 (Codex makes the same remark, REVIEW_4 §1.3).
* The degree-parity statement used in Lemma E1ˢ was checked on the 32 character monomials and on nine examples
  (logs and algebraic functions of degree 0): the components of dc odd in r1 only (either w3-parity) vanish in all.

## C. Provenance and rigor of `out_ktop.txt` (from the dimension agent's final report; affects README §9 wording)

* Equation side: k = 0 exact over ℚ; k = 1 exact over ℚ for the three weight-0 pairs, modular (p = 2147483629, high
  block of full column rank, hence still an upper bound over ℚ) for the coupled pairs; k = 2 (D = 10) and k = 3
  (D = 9, weight-0 pairs only) modular upper bounds. The coupled systems converge slowly in D (S → P°, k = 2:
  60, 52, 46, 42, 40 for D = 6 … 10); at k = 3 the coupled pairs did not converge (S → P°: 118 at D = 12, predicted
  112) and are not in the table.
* Lower bounds: explicit solutions verified symbolically for k ≤ 1; for k = 2 verified exactly at 3 rational points
  × 8 rational null covectors (not a symbolic identity). So k ≤ 1 is exact both ways; k = 2 is an upper bound over ℚ
  meeting a point-verified family. Codex's independent suite has exact rational ranks and explicit conserved symbols
  for its pairs. README §9 ("exact: high block of full column rank, finite type") should be reworded accordingly.
* `out_ktop.txt` sections 1–4 are from one full run of `ktop.py`; section 5 was appended from a separate run of that
  function after a stall (fixed seed added). A fresh full run of the edited script has not been done (≈ 8 min).
* All solutions found are rational in (x, y, z, w3) with denominators x, x + y, w3 only.
