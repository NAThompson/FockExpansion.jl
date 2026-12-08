# TASK 1 for Codex — independent workstream (do this BEFORE reading any of Claude's files in this directory)

You are a formal collaborator on this study, not a reviewer. Read `derivations/symmetry_full/COLLAB.md` and, for
background only, `derivations/symmetry_all_orders/README.md` (the L = 0 theorem and its method). Do NOT read
`derivations/symmetry_full/README.md`, `NOTES_claude.md` or Claude's scripts there until this task is finished:
the point is an independent derivation. Write only inside `derivations/symmetry_full/codex/`. Do not commit.
Python: `~/.venvs/sao/bin/python` (sympy, numpy, mpmath, python-flint available).

## Problem
H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E on ℝ⁶ ∋ (r⃗1, r⃗2). The L = 0 theorem says: no nontrivial differential
symmetry operators (HS = RH, mod AH) of the S-wave equation when Z₁λ ≠ 0. New question: the full operator, no L = 0
restriction. "Maybe there are no symmetries from S states to S states, but there are symmetries mapping S states to
P states, etc."

## What I want from you (in order of priority)
1. **Reduced sector operators, derived by you.** For ψ = r⃗1 f + r⃗2 g (odd-parity P), ψ = (r⃗1×r⃗2) h (even-parity P),
   and at least one D sector, with f, g, h functions of the triangle (your choice of coordinates, e.g. (r1, r2, r12)
   or (r1², r2², r⃗1·r⃗2)), derive the reduced operators H_P etc. such that H₆ψ has the same form. Verify them
   symbolically against the six-dimensional Laplacian. State them explicitly in `codex/INDEPENDENT_1.md`.
2. **Intertwiner search with no structure assumed.** Unknown-coefficient search for differential operators D mapping
   scalar functions of the triangle to the P^o sector (pair of operators), to the P^e sector, and if cheap to a D
   sector, with H_L D = R H_S, modulo D ~ D + A H_S. Orders 1 and 2 at least (3 if cheap). Truncated power series
   about a rational base point with exact (rational or modular) arithmetic is fine; say exactly what the computation
   proves and what is only evidence (truncation, projected-kernel counts, primes). Also P → P (both parities) if
   feasible. Controls, which must find the known operators or the method is wrong:
   * Z₁ only (λ = 0, Z₂ = 0): Runge–Lenz vector of electron 1 maps S → P^o (order 2); L⃗1 maps S → P^e (order 1);
     p⃗2 maps S → P^o (order 1), …
   * Z₁, Z₂ (λ = 0): both Runge–Lenz vectors, L⃗1.
   * λ only: centre-of-mass momentum p⃗1 + p⃗2 (S → P^o, order 1), relative Runge–Lenz.
   * helium (Z₁ = Z₂ = 2, λ = 1), a generic (Z₁, Z₂, λ, E), and E = 0.
   Report a table: couplings × target sector × order → number of intertwiners mod A H_S.
3. **First-order symmetries on ℝ⁶, couplings symbolic.** S = ξ(x)·∇ + c(x) with HS = RH: ξ must be a conformal
   Killing vector of ℝ⁶ (28-dimensional); solve the remaining conditions exactly for all (Z₁, Z₂, λ, E) and list the
   cases. (Expected for Z₁λ ≠ 0: the three L_i and the constant.)
4. **Your own view of the theorem.** Before seeing Claude's proof: what do you expect the classification to be
   (a) for operators on ℝ⁶, (b) for intertwiners out of a fixed-(L, parity) sector? Is anything nontrivial possible
   that is not a polynomial in L⃗ (think about parity on a fixed-L sector, exchange for Z₁ = Z₂, non-rotation-invariant
   coefficient functions such as functions of the normal of the triangle plane)? How would you adapt Steps A/B of
   the L = 0 proof to T*ℝ⁶, and what new obstacles do you see? If you can, give your own proof sketch or a
   counterexample candidate.

## Deliverables
`codex/INDEPENDENT_1.md` (findings, explicit formulas, table, what is proved vs evidence), scripts and their outputs
in `codex/`. Append a short dated entry to the Decision log in `COLLAB.md`. Keep runs under ~20 minutes of compute.
