# TASK 3 for Codex — Theorem 2′: independent attempt (before reading Claude's Part 2 text)

Read the new "Part 2" section of `derivations/symmetry_full_analytic/COLLAB.md`, README §6 of the same directory
(what is missing, as agreed in your REVIEW_2), and `derivations/symmetry_full/README.md` §3 (frame trick, planar
motion on C = {L = 0}; now audited: `derivations/symmetry_full/audit/AUDIT.md`). Do NOT read any new README text
titled "Part 2" or `ktop.py` in `symmetry_full_analytic/` until you are done. Write only in
`derivations/symmetry_full_analytic/codex/`. No commits.

Goal: prove Theorem 2′ (matrix intertwiners with analytic coefficients between fixed-(L, parity) systems, any
order: H_𝒮′D = RH_𝒮 ⇒ D = AH_𝒮 + κδ), or come back with a sharp obstruction.

A route to try first and to break if wrong (coordinator's sketch, unverified):
(a) By the frame trick a twisted conformal Killing symbol σ ∈ K_k(𝒮 → 𝒮′) is the same as an SO(3)-equivariant matrix
    λ = Y′σY⁻¹ of functions on C, polynomial of degree k in the momenta along C, with Dλ ≡ 0 mod T on C.
(b) On C motion is planar; fix the plane, identify it with ℂ; (q1, q2) ↦ w is the Hopf/KS map ℂ² → ℝ³_w and
    C ∩ plane = {J = 0}. λ is a finite sum of weights m (|m| ≤ j + j′) under in-plane rotation. Weight 0 is the
    L = 0 problem: conformal Killing tensors of the conformally flat ℝ³_w, polynomial in w. For weight m ≠ 0
    multiply by the conserved complex momentum of weight −m, p̄_{1c}^m: the product has weight 0, is polynomial in p
    of degree k + |m| and flow invariant mod T, so it is a polynomial conformal Killing tensor of ℝ³_w; divide back
    (unique reduced form) ⇒ λ_m rational in the planar Cartesian coordinates ⇒ σ over 𝔽 (which radicals exactly?).
    The same multiplication should reduce the inhomogeneous twisted equations (forcing over 𝒪) to flat scalar ones,
    giving unipotency and "single valued ⇒ algebraic" by the [SL] argument.
(c) Same sector 𝒮 = 𝒮′ ≠ S: a fixed vector of the quotient is D′ + c·1, dc algebraic; show c ∈ 𝔽 + ℂ by running
    the steps of [SF §3] with the degree-0 primitive carried along (note: here c is a function on triangle space, so
    the parity argument of [SL] Lemma E1 is available again).

Please: (1) decide whether (a)–(c) is right; write your own proof or the precise failure (things to test: mod T
versus mod (T − E); weight-0 polynomial in p on J = 0 ⇔ polynomial in ξ_w; T on J = 0 equals 2|w||ξ_w|²; injectivity
of multiplication by the momentum factor; reflection/parity constraints; whether poles of the rational solutions
matter; the base field of the cover; the case E = 0; D sectors). (2) Independently compute dim K_k(𝒮 → 𝒮′) for
small k for S → P°, S → Pᵉ, P° → P°, Pᵉ → Pᵉ, S → Dᵉ from the prolonged top-order systems (exact), and say what the
route predicts. (3) State your position on Theorem 2′.
Deliverable: `codex/INDEPENDENT_3.md` (+ scripts/outputs), one dated line in the Part 2 decision log of `COLLAB.md`.
