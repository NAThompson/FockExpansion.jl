# TASK 1 for Codex — independent port (do this BEFORE reading Claude's README in this directory)

You are a formal collaborator. Read `derivations/symmetry_full_analytic/COLLAB.md`, then as background
`derivations/symmetry_logs/README.md` (Lemma FT, Proposition ST, Lemma E1, Theorems A, B for the L = 0 problem — you
reviewed it earlier: `derivations/symmetry_logs/codex/`) and `derivations/symmetry_full/README.md` (Theorems 1, 2 for
coefficients in 𝔽₆; you co-signed them in `derivations/symmetry_full/codex/REVIEW_3.md`). Do NOT read
`derivations/symmetry_full_analytic/README.md` or Claude's scripts there until this task is finished. Write only in
`derivations/symmetry_full_analytic/codex/`. Do not edit `derivations/symmetry_full/`. Do not commit.

## Problem
Extend Theorems 1 and 2 of `symmetry_full` from coefficients in 𝔽₆ to coefficients analytic near one point, any order:
* Theorem 1′ (ℝ⁶): H = −½Δ₆ + V − E, Z₁λ ≠ 0; S of finite order with coefficients analytic near x⁰ (H analytic at
  x⁰), HS = RH near x⁰ ⇒ S = AH + P(L̂).
* Theorem 2′ (sectors): matrix intertwiners D with analytic coefficients between the reduced fixed-(L, parity)
  systems, H_B D = R H_A ⇒ D = A H_A + κ·δ_AB.

## What I want, in order
1. **Finite type in d = 6, all n.** For σ(x, ξ) homogeneous of degree n in ξ ∈ ℂ⁶, reduced mod |ξ|², with
   ξ·∇σ ≡ F mod |ξ|²: prove that for some N = N_n all derivatives of order N of σ are constant-coefficient
   differential expressions in F. Give a proof valid for every n (and every d ≥ 3 if natural), with the best N you can
   prove; say which N is only certified for small n (`derivations/symmetry_full/ckt_degree_bound_r6.py` has n ≤ 3).
2. **The reduction step with a nonzero trivial space.** In `symmetry_logs` §6 the Γ′-fixed symmetries are ℂ·1 and a
   fixed vector of V_n/ℂ·1 gives S = S′ + c with one additive primitive c, killed by Lemma E1. On ℝ⁶ the fixed
   symmetries are T = U(so(3)) (by Theorem 1), so a fixed vector of V_n/T_n gives γS − S ∈ T: S = S′ + Σ c_j t_j,
   t_j ∈ U(so(3)), c_j primitives of closed algebraic 1-forms. Work out and prove what replaces Lemma E1 (state the
   singular set Σ ⊂ ℂ⁶, the cover U′, the ring 𝒪, where Grothendieck's comparison theorem is used). Watch for: the
   parity argument of Lemma E1 (degrees of character components) fails on ℝ⁶ because ℂ(q) has elements of every
   degree; logarithmic terms in s¹ can a priori interfere with the residue argument B1; E = 0.
3. **Sectors.** Does Lemma FT extend to the matrix systems H_𝒮 = H_S·1 + c¹ + c⁰ (first-order couplings)? Prove or
   refute. Then the monodromy step: the top-order equation is now a conformal Killing equation twisted by c¹; its
   solutions are no longer obviously polynomial. Is the monodromy of Γ′ on the space of analytic intertwiners still
   unipotent (on a suitable finite cover)? Are fixed elements algebraic? Prove, or isolate precisely the missing
   lemma, or find a counterexample to the route.
4. Theorem A′ (coefficients in 𝔽₆[c₁, …, c_m], dc_j ∈ 𝔽₆dx) if it comes cheaply.

Deliverable: `codex/INDEPENDENT_1.md` (statements, proofs, what is proved / certified / argued / open), small
scripts with outputs if useful, and one dated line in the Decision log of `COLLAB.md`.
