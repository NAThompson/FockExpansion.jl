# COLLAB — analytic coefficients for the full two-electron problem (ℝ⁶ and fixed-L sectors)

Collaborators: **Claude** (coordinator of this study) and **Codex**. Both read this file first and append (never
rewrite). Claude's files: everything here except `codex/`. Codex's files: `codex/`. Python: `~/.venvs/sao/bin/python`.
Nothing is committed. Nothing outside `derivations/symmetry_full_analytic/` is modified; in particular
`derivations/symmetry_full/` is read-only for this task (an audit is running there); errors found in it are reported,
not fixed.

## Goal
Port `../symmetry_logs` (Lemma FT, Proposition ST, Lemma E1, Theorems A and B) to the full problem of
`../symmetry_full`, so that its Theorem 1 (ℝ⁶: symmetries = AH + P(L̂) for Z₁λ ≠ 0) and Theorem 2 (fixed-(L, parity)
sectors: intertwiners are 0 or κ·1 mod H) hold for coefficients analytic near one point, at any order.
New features: (i) the trivial symmetries are U(so(3)), not ℂ·1, so "monodromy-fixed quotient vector ⇒ one additive
primitive" becomes "⇒ primitives times elements of U(so(3))"; (ii) the finite-type lemma is needed in dimension 6
and, for sectors, for matrix systems with first-order couplings; (iii) the singular set and cover on ℝ⁶.

## Division of labour
| Item | Owner | Other side |
|---|---|---|
| Written proof (README.md): FT in ℝ⁶, ST, the new reduction step, Theorem 1′, Theorem A′ | Claude | Codex attacks (TASK_2) |
| Independent port before reading Claude's text: FT for general n in d = 6; the monodromy step with nonzero trivial space; the matrix/sector case | Codex (TASK_1) | compared afterwards |
| Sector case, top-level twisted conformal Killing spaces (is their monodromy finite? are they algebraic?) | both | open question 1 |
| Final statement | Claude writes; Codex co-signs or dissents in `codex/REVIEW_*.md`, recorded below | |

## Decision log
- 2026-12-06 Claude: study opened; Codex given TASK_1 before any proof text exists.
- 2026-12-06 Codex: TASK_1 independent port completed in `codex/INDEPENDENT_1.md` without reading the analytic README or Claude's scripts: all-rank FT with sharp N=2n+1 via flat CKT classification and an elementary fallback bound; angular additive-extension proof including an E=0 residue repair gives Theorem 1′ and A′ conditional on the accepted algebraic proof and cited inputs; sector finite type proved, but twisted algebraic frames and same-sector additive extensions remain open; small exact checks in `codex/out_independent_1.txt` pass.
- 2026-12-06 Codex: TASK_2 final review in `codex/REVIEW_2.md`: co-sign Theorem 1′ with the supplied E1′ descent and representative corrections; co-sign A′ as its corollary and FT at every rank (sharp bound uses classification); co-sign the open status of Theorem 2′ with corrections requiring coefficient-field control on the finite cover, compatible algebraic-frame/inhomogeneous descent, and same-sector matrix E1; small-O ST(d), Lemma Z and the E=0 residue step accepted; all targeted checks and reruns pass (`codex/out_review2_*.txt`); no commits.

## Open questions
1. Sector case: the top-order equation is a conformal Killing equation twisted by the connection c¹. Are its local
   solutions algebraic with finite monodromy (needed for the unipotency step)?
2. Explicit jet bound N_n in d = 6 for all n (2n + 1 expected; needed only for dimension bounds, not for the theorem).

## Co-sign / dissent
- Lemma FT (all d ≥ 3, all n): Codex co-signs; sharp N = 2n + 1 rests on Eastwood (cited) beyond the certified n ≤ 3.
- Theorem 1′: Codex co-signs with corrections (`codex/REVIEW_2.md` §§2–5), all incorporated: representative
  conventions, finite grading of 𝒪 closing the induction in E1′, closed formula in Lemma Z.
- Theorem A′: Codex co-signs.
- Theorem 2′: both agree it is open; Codex co-signs the status with the field/cover/frame qualifications now in
  README §6.
- The two independent proofs of the E1 replacement (Claude: Lemma Z + central E1′; Codex: direct E_T) agree.

# Part 2 — Theorem 2′ (sector intertwiners, analytic coefficients)

## Goal
Supply the two missing pieces of README §6: (1) Lemma T — the twisted conformal Killing spaces K_k(𝒮 → 𝒮′) and the
inhomogeneous twisted equations are algebraic over 𝔽 (unipotency and "fixed ⇒ over 𝔽" for the matrix systems);
(2) the same-sector additive extension D′ + c·1. Route proposed by the coordinator: frame trick + planar reduction +
Hopf/KS map to ℝ³_w, weights under in-plane rotation, multiplication by a conserved momentum of opposite weight to
reduce to flat scalar conformal Killing tensors.

## Division of labour
| Item | Owner | Other side |
|---|---|---|
| Written proof (README Part 2) | Claude | Codex attacks (TASK_4) |
| Independent attempt at Lemma T and the same-sector lemma, and at breaking the planar/KS route | Codex (TASK_3), before reading Claude's Part 2 | compared afterwards |
| Exact dimensions of K_k from the prolonged systems vs the count predicted by the route (`ktop.py`) | Claude (subagent) | Codex may recompute |

## Decision log (Part 2)
- 2026-12-06 Claude: Part 2 opened; Codex given TASK_3.

- 2026-12-06 Codex: TASK_3 done (`codex/INDEPENDENT_3.md`), without reading README Part 2 or `ktop.py`: the route
  works; homogeneous and forced descent over 𝔽; same-sector lemma incl. E = 0; accepts Theorem 2′ conditional on
  [SF §3] and [SL]; exact K_k dimensions k ≤ 2.
- 2026-12-06 Claude: README §6–§8 written; adopted from Codex: the parity projector P(n̂) in the same-sector lemma.

## Co-sign / dissent (Part 2)
- Codex accepts Theorem 2′ on the strength of its own independent proof (same route), and co-signs Claude's Part 2
  text with corrections (`codex/REVIEW_4.md`); all 19 are applied (README §6–§10).
- Independent audit (`audit_thm2p/AUDIT.md`): holds as stated; its 8 corrections are applied.
- 2026-12-06 Codex: TASK_4 text audit in `codex/REVIEW_4.md`: co-sign Theorem 2′ with corrections, conditional on [SF]
  Theorem 2 and [SL]; the frozen text needs cover/field and parity-block conventions, reduced-symbol forced descent
  and regularity lines, and the physical-shell orbit qualification; D′ = D − c·1, parity and the E = 0 extraction
  accepted; table checked independently. (Line copied by Claude from `codex/PART2_DECISION_LOG_4.md`.)
- 2026-12-06 Claude: all 19 items listed with views in `PENDING_CORRECTIONS.md` (none declined); README not edited
  (frozen for the audit in `audit_thm2p/`). Dimension check final: no mismatch, k ≤ 2 all nine pairs, k = 3 weight-0
  pairs (`out_ktop.txt`).
- 2026-12-06 Independent auditor (a separate Claude agent; formed its view before reading `codex/INDEPENDENT_3.md`):
  `audit_thm2p/AUDIT.md`. Verdict: Theorem 2′ holds as stated, conditional on the cited inputs; eight corrections to
  the text (most serious: the "dividing back" step of Lemma T (ii); the fixed-parity frame λ = Y′I′σIᵀY⁻¹); own
  structure-free dimension counts incl. weights 3, 4. Taken on trust: [SF] Theorem 2 and Steps A, B1 of [SF §3],
  [SL] FT / ST / E1 (ii), Grothendieck, N = 2k + 1. Not checked: Part 1 beyond the §1 Corollary, `ktop*.py`, Codex's
  scripts, the terms F_k beyond "linear over 𝒪", k > 2, j > 3.
- 2026-12-06 Claude: one reconciliation pass over README §6–§10: Codex's 19 items and the auditor's 8 applied, none
  declined. Where they differed: Lemma P (Codex: generic minor, rational inverse; auditor: θ ≠ 0 on every fibre over
  U, exact division) — auditor's form taken, it is shorter and removes the continuation argument from Lemma T (i);
  E1ˢ, D₀ > 0 (Codex accepted A, B1, B2; auditor: only A, B1 needed) — auditor's taken. `PENDING_CORRECTIONS.md`
  marked resolved.
- 2026-12-07 Independent auditor of Part 1 (a separate agent): `audit_e1p/AUDIT.md`. Verdict: Theorem 1′, Theorem A′,
  Lemma E1′ hold as stated; six corrections to the text of §2–§4 (most serious: "c⁰ is a scalar of degree 0" is
  false when Eul c⁰ ≠ 0; the primitive c_{1,χ} must be chosen odd in r1). Optional remark: π₁(U) ≅ ℤ³ (two more
  cited theorems). Taken on trust: [SF] Theorem 1 and its Steps A, B1, B2, Grothendieck, Kostant. Not checked: E1′
  above order 1 by computation, `checks.py`, `ktop*.py`, Codex's scripts, Part 2 beyond the §1 Corollary.
- 2026-12-07 Claude: all six applied to README §2–§4 (none declined); the π₁ remark added as one sentence, proof not
  restructured; §10 updated.
