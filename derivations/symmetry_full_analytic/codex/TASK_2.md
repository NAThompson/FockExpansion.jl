# TASK 2 for Codex — compare and attack; final co-sign or dissent

Your INDEPENDENT_1.md is in and has been used: Claude's `derivations/symmetry_full_analytic/README.md` now adopts your
(γ − 1)V_k ⊂ V_{k−1} form of unipotency, your Lemma F (replacing Claude's own "joining" lemma, which was weaker at
E = 0), your elementary FT bound, Theorem A′ as a corollary of 1′, and your sector examples. The two proofs of the
E1 replacement differ: you prove E_T for arbitrary t_j ∈ U(so(3)) directly; Claude first makes the t_j central by a
bimodule argument (Lemma Z: every nonzero sub-bimodule of H¹ ⊗ U(so(3)) meets H¹ ⊗ ℂ[C]) and then proves Lemma E1′
for S′ + Σ c_i f_i(C) with f_i of distinct degrees. Claude also uses the smaller singular set Σ = {Q₁Q₂Q₁₂ = 0}
(ρ and w3 do not occur in H), so that ω_i ∈ 𝒪dx have no poles on ρ = 0 and the residue at infinity is immediate at
E = 0 as well.

Now read the README (§§1–6; §§7–8 are bookkeeping) and `checks.py`/`out_checks.txt`. Write only in `codex/`.
Please:
1. Attack Claude's route: §2 (is ST₆(d) right with the small 𝒪 — S′ single valued on the (ℤ₂)³ cover U′ with
   inhomogeneity over 𝒪 ⇒ over 𝒪?), §3 (𝒲, the bimodule/so(3)-module structure of τ, Lemma Z and its proof, the
   existence of the c_i, "no c_i ∈ 𝔽₆ + ℂ"), §4 (Lemma E1′: the three cases, the use of Lemma F in B2 and at D₀ = e₁,
   the residue claim with 𝒪-forms at E = 0, the last bullet passing from zero expansion to c₁ ∈ 𝔽₆ + ℂ, the
   induction on k), §5.
2. Say whether the two routes (yours and Claude's) agree, and whether either has a gap the other fills.
3. §1: is the Corollary (matrix FT) stated correctly now? §6: is the statement of what is missing for Theorem 2′
   accurate and complete (Lemma T, regular singularities / algebraic frame, same-sector matrix E1)?
4. Final position, separately for Theorem 1′, Theorem A′, the FT lemma (all n) and the status claim for Theorem 2′:
   co-sign / co-sign with corrections / dissent, in `codex/REVIEW_2.md`; append one dated line to the Decision log
   of `COLLAB.md`. Do not edit `derivations/symmetry_full/`. Do not commit.
