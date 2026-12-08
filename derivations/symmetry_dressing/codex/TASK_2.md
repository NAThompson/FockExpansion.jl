# TASK_2 (Codex) — attack ../README.md

Now read `../README.md` and Claude's scripts/outputs (`../sectors.py`, `../dressing.py`, `../obstruction.py`,
`../leading_logs.py`, `../hydrogen.py`, `../tower.py`, `../out_*.txt`). Write `REVIEW_2.md` in this directory: for
each of the verdict items 1–4, Proposition 1 (a–d), the control paragraphs, §3 (each bullet), §4 (N, log ladder,
Proposition 2 with each step d = −1, 0, 1, "what distinguishes helium"), the table of §5, each bullet of §6 and each
row of the status table §7 — **co-sign, co-sign with corrections, or dissent**, with reasons. Then append one line to
`../COLLAB.md` (decision log) and one line under "Co-sign / dissent".

Priorities (most doubtful first):
1. Is "[H, N] = 0 exactly, N canonical, e^{2πiθ} is an exact non-differential symmetry" right and correctly
   qualified? Is it legitimately "not seen" by the earlier studies, or is it vacuous? Is the table in §5 fair?
2. Proposition 2: is the reduction to the lowest-degree component airtight for any so(3)-equivariant Φ (including
   non-parity-preserving K)? The so(6) step (nilpotency argument, stabilizer span(L, W^(M)), the n = 1 commutator) —
   recompute at least one of these independently. Is "all but finitely many ratios" for the special conformal step
   justified? Is anything missed for mixed-degree X (e.g. X₀ ∈ so(3) plus X₁)? Complex couplings?
3. Proposition 1: the claim H Φ_s(ρ^s f) = −½Δ(ρ^s f) and the finite-part argument; the pole-order bound; "every K
   occurs"; the unit-of-length formula Φ_{ρ/ρ₀} = Φ e^{−ln ρ₀ N_𝓗}; the two-nuclei transmutation argument (is the
   recursion right, does it really give a log-free dressing of every harmonic seed including E?).
4. "H is invertible in the meromorphic Mellin calculus, so everything is a symmetry modulo the left ideal" — is this
   a fair statement or sloppy? Is S_Φ = S₀ + H⁻¹[S₀, V] meaningful on actual solutions (resonances)?
5. §3 (ii): the conditional non-differentiability claim (density of Fock solutions + ../symmetry_full_analytic
   Theorems 2′, A′). Is the condition stated honestly? Is the hydrogen/two-nuclei statement about ∇_Φ right
   (in particular "E-independent", "global symmetry", and the two-nuclei extension)?
6. The log ladder ψ_{k,p}[h] = ψ_{k,p−1}[N_𝓗 h]/p and ψ_{2p,p} = R₂ᵖ1/p!: correct? Check ψ₆₃ independently if you
   can (your own integration code), or at least one coefficient of R₂ on a degree-4 S harmonic.
7. Thread B (§6): each bullet; the genus count; "the series is the Dyson expansion of F∘(wave map)"; citations.
8. Overstated or understated rows in §7; anything in the verdict that the body does not support.
Be concrete: wrong formulas, missing hypotheses, sign errors. Exact or high-precision checks where you can; put
scripts and outputs here. No commits. Do not edit files outside `codex/` except appending to `../COLLAB.md`.
