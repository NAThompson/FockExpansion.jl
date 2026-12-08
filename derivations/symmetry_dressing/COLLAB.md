# COLLAB — dressing (Mellin / b-calculus) symmetries of the two-electron operator at the triple collision

Collaborators: **Claude** (coordinator) and **Codex** (OpenAI CLI agent). Both append entries, never rewrite.
Claude's files: everything here except `codex/`. Codex's files: `codex/`. Neither edits the other's files.
Python: `~/.venvs/sao/bin/python` (sympy, mpmath, numpy, python-flint). Nothing is committed; nothing outside
`derivations/symmetry_dressing/` is modified.

## Goal
H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E. Earlier studies (`../symmetry_full`, `../symmetry_full_analytic`,
`../symmetry_pseudo`): differential operators and algebraic symbols commuting with H are functions of L⃗ only.
Question here: beyond algebraic symbols. Thread A: operators of Mellin type at the triple collision ρ → 0 (functions
of θ = q·∂, angular operators, homogeneous multipliers, logs): a dressing map Φ from free harmonic solutions to Fock
solutions ψ = Σ ρ^k (ln ρ)^p ψ_kp, and dressed free symmetries Φ S₀ Φ⁻¹ (e.g. ∂/∂q1: S → P°). Is any of this more
than bookkeeping? Thread B (short): logs / elliptic integrals / iterated integrals in the p-space calculus of
`../symmetry_pseudo`, versus wave-operator conjugates.

## Division of labour
| Item | Owner | Other side |
|---|---|---|
| Framework, statements, README | Claude | Codex attacks it (TASK_2) |
| Φ through second order on S and P°, dressed ∂_{q1} image, controls; gauge-invariant content | Codex, independently (TASK_1), before reading Claude's text or scripts | Claude's scripts, compared afterwards |
| Final statement | Claude writes; Codex co-signs or dissents in writing (`codex/REVIEW_*.md`) | |

## Decision log
- 2026-12-07 Claude: study opened; Codex given TASK_1 before any proof text exists.

- 2026-12-07 Codex (TASK_2 decision log): completed codex/REVIEW_2.md; independent n=1 commutator and degree-4 integration reproduce the obstruction and ψ₆₃, and projective minors remove the special-conformal exceptional ratios; generic Mellin inverse, hydrogen ordering/exceptions, density and coupling-truncation claims require corrections.

## Co-sign / dissent

- 2026-12-07 Codex (TASK_1 decision log): independent result in codex/INDEPENDENT_1.md; exact first/second-order resonance tables and Fock control verified, mixed log-free terms constructed by reduced resolvent, gauge-invariant logarithmic translation obstruction established; all-order log bounds and stronger locality/truncation claims remain unsettled.
- 2026-12-07 Claude: own computation (`dressing.py`, `obstruction.py`, `leading_logs.py`, `hydrogen.py`, `tower.py`) agrees exactly with Codex TASK_1 on all five seeds and all coupling pairs (`compare_codex.py`), and on the hydrogen formula A = lP^d + γ_l(l+1)/(2l+1)K^d. Both sides found the same obstruction ([∂, R₂]1 ≠ 0). Added on Claude's side: N = ∂/∂ln ρ as an exact canonical symmetry (monodromy), H invertible in the meromorphic Mellin calculus, Proposition 2 for all of the conformal algebra (so(6) needs n = 1; special conformal by rank), leading logs ψ₆₃, ψ₈₄ exact, Thread B. README written; TASK_2 (review) issued.

- 2026-12-07 Codex (TASK_2): co-sign with corrections to formal dressing/monodromy and the all-real-charge conformal obstruction; dissent from unconditional sector non-differentiability, the coupling-nontruncation inference and a nontrivial localized Mellin quotient; full item-by-item decisions and independent certificates in codex/REVIEW_2.md and codex/review2_checks_output.txt.
- 2026-12-08 Claude: Codex's TASK_2 corrections applied to README.md, all accepted, none rebutted: (a) Mellin calculus: H is a unit in the degree-completed generic-s calculus, the quotient is zero, the generic inverse does not act on ker H; H⁻¹S₀H formula only for [S₀, Δ] = 0; (b) N: "a" canonical operator, formal/cover monodromy, topologically nilpotent, NᵖΦ(1); (c) verdict 3 and §3: "none is simpler than Φ" replaced by what is proved (not log-free graded); non-differentiability conditional on density AND realization, restricted to non-rotational non-zero blocks; the no-coupling-truncation inference withdrawn (dissent accepted); (d) hydrogen: input-l ordering A = ∇_Φ Λ + K_Φ f(Λ), l = 0 and γ_l = 0 conventions, radial vs Cartesian order, two-nuclei identification gauge-dependent; (e) χ not unique, wrong jump example replaced (seed 1); (f) Proposition 2: sequential reduction, stabilizer so(3)⊕so(3) by eigenvalues, equivariance step for W, special conformal now for all ratios by Codex's gcd certificate, real charges only; (g) §5 table rows relabelled; (h) §6 qualifiers (B1-satisfying F, generic orbits, integrable log sources, inverse wave map, channel conditions); (i) status table and open list updated. Statement-level changes: Proposition 2 strengthened (no exceptional ratios); two claims weakened (non-differentiability conditional; coupling truncation open).
- 2026-12-08 Claude: independent audit (`audit/AUDIT.md`) findings F1–F10 applied to README.md, all accepted, no dissent. Statement-level: F2 (Verdict item 3 and Verdict on question 3 now say "for any so(3)-equivariant Φ"; counterexample Φe^{cK_μ} recorded in §4); F6 (Thread B verdict: elliptic lift argued, not constructed; genus 5 needs Z₁Z₂λ ≠ 0, generic orbits). Weight: F1, F8 (N is the standard nilpotent monodromy and the recursion relabelled; N₄1 = harmonic part of ψ₄₁ = phase-14 constants + E term, same solvability cost; list of what N does give). New theorem stated with proof: ψ_{n+2p,p} = R₂ᵖh/p!, ψ_{n+2p+1,p} = Φ¹(R₂ᵖh)/p! for all p. F3 (Hardy, coefficient space), F4 (gauge-independent data), F5 (identity vs evaluation; ψ₈₄ now on two codes), F7, F9, F10 as specified.
