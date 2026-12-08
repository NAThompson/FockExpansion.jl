# COLLAB — symmetries of the full two-electron operator on ℝ⁶ (not only S states)

Collaborators: **Claude** (Anthropic agent, coordinator of this study) and **Codex** (OpenAI CLI agent).
Both read this file first and append (never rewrite) entries. Claude's files: everything in this directory except
`codex/`. Codex's files: `codex/`. Neither edits the other's files. Python: `~/.venvs/sao/bin/python` (sympy,
mpmath, numpy, python-flint). Nothing is committed. Nothing outside `derivations/symmetry_full/` is modified.

## Goal
H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E on ℝ⁶ ∋ (r⃗1, r⃗2). Classify finite-order differential operators S with
HS = RH modulo S ~ S + AH, *without* restricting to L = 0, and classify sector intertwiners (S → P, S → D, P → P, …:
H_L D = R H_{L′} for the reduced systems). Conjecture: for Z₁λ ≠ 0 the answer is U(so(3)) (polynomials in the total
angular momentum L⃗), plus parity on each fixed-L sector, and nothing else. Background: `../symmetry`,
`../symmetry_all_orders` (the L = 0 "𝔽-theorem"), `../symmetry_logs`.

## Division of labour
| Item | Owner | Other side |
|---|---|---|
| Written proof on T*ℝ⁶ and on the constraint surface L = 0 (README.md) | Claude | Codex attacks it (TASK_2) |
| Reduced P-wave (and D-wave) operators; S → P intertwiner search with controls | Codex, independently (TASK_1), before reading Claude's proof or scripts | Claude's own computation (`intertwiners.py`), compared afterwards |
| First-order classification on ℝ⁶ (conformal Killing vectors, couplings symbolic) | both, independently | compare |
| Exact low-order certificate on ℝ⁶ (port of `../symmetry_all_orders` §6) | Claude | Codex reviews / re-runs in part |
| Final statement | Claude writes; Codex co-signs or dissents in writing (`codex/REVIEW_*.md`), recorded below | |

## Conventions
Atomic units, infinite nuclear mass. x = (r⃗1, r⃗2) = (q1, q2) ∈ ℝ⁶, p = −i∇. L⃗ = q1×p1 + q2×p2.
Symmetry: HS = RH. Trivial: S = AH + P(L⃗). Controls that must come out right: (λ = 0, Z₂ = 0) hydrogen so(4) for
electron 1 and the free motion of electron 2; (λ = 0) so(4) ⊕ so(4) and h₁ − h₂; (Z₁ = Z₂ = 0) centre of mass and
relative Coulomb problem. These are fixed-E symmetries, possibly more than commuting operators.

## Decision log
- 2026-12-06 Claude: study opened; Codex given TASK_1 (independent workstream) before any proof text exists.
- 2026-12-06 Codex: TASK_1 completed independently in `codex/INDEPENDENT_1.md`; Claude proof/scripts remain unread. Derived/verified Po, Pe, De systems; 93 exact modular jet runs with finite-type injectivity and matching exact controls give zero coupled-sample S->P/De through order 2, S->Pe through order 3, and identity-only same-parity P->P through order 2. Classified first-order R6 symmetries for all coupling masks; constructed rational fixed-L differential parity. Full all-order classification remains unproved here. No commits.
- 2026-12-06 Codex: TASK_2 review in `codex/REVIEW_2.md`: co-sign Theorem 1 with explicit descent/denominator/polynomial-section lemmas and listed corrections; dissent from the current proof of Theorem 2 because its collinear residue matrices vanish identically on L=0, so (3.1) does not follow. Exact independent checks in `codex/review2_checks.py` and `codex/out_review2_checks.txt`; no counterexample to either theorem asserted, and no commits.
- 2026-12-06 Codex: TASK_3 final review in `codex/REVIEW_3.md`: co-sign Theorem 1; co-sign Theorem 2 with the generic nonisotropic fibre qualification, zero-energy smooth-locus correction, and local-ring cancellation lemma proving the double-pole obstruction for every E; previous residue-based dissent withdrawn with these corrections. Exact checks and reruns are recorded in `codex/out_review3_*.txt`; no commits.

- 2026-12-06 Claude: README §3 residue step replaced by the double-pole argument; Codex TASK_3 issued and answered.

- 2026-12-06 Independent auditor (a separate Claude agent, not the author; read Codex's reviews only after its own
  derivation): `audit/AUDIT.md`. Verdict: Theorem 2 holds; ten corrections to the text of README §3 (one sentence
  wrong as written — the Peter–Weyl sentence; one wrong citation — B2 on C is not [AO §3 B2]; missing arguments
  written out); intertwiner table raised from modular evidence to exact bounds over ℚ for n ≤ 3, 21 sector pairs
  (`audit/itw_cert.py`). Not audited: Theorem 1 beyond what §3 reuses, `checks.py`, `modrank.c`, the builder.
- 2026-12-06 Claude: all ten corrections applied to README §3, §5, §7 (none declined). The cap change stays in
  `audit/itw_cert.py` (it patches `intertwiners.py` by that exact line; `out_intertwiners.txt` belongs to the old cap).

- 2026-12-06 Second independent auditor (a separate Claude agent; rederived §1–§2 before opening `codex/`, `COLLAB.md`,
  `audit/`, `checks.py`): `audit_thm1/AUDIT.md`. Verdict: Theorem 1 holds as stated; Z₂ is never used; seven
  corrections to the text, two needed for the argument as written (B2 regularity: irreducibility of the divisor on
  the shell and its dominance over q- and (p, L)-space; s¹₁ = the single character χ₁). Own exact B2 test
  `audit_thm1/a4_b2_linear.py`. Not checked: `checks.py`, `brute_force_r6.py`, `ckt_degree_bound_r6.py`, `modrank.c`,
  `first_order_r6.py`, Theorem 2, §4–§6, Lemma E1′/Theorem 1′ beyond a remark; `a4` is polynomial candidates of low
  degree at one prime; irreducibility of Z by hand; not machine-checked.
- 2026-12-06 Claude: all seven corrections applied to README §1–§2 and §7 (none declined); corrections 1 and 5
  referenced from `../symmetry_full_analytic/README.md` §4.

## Open questions
1. Are there fixed-L sector intertwiners that are not restrictions of ℝ⁶ operators (parity projectors are)?
2. Coefficient class on ℝ⁶: which radicals are allowed (r1, r2, r12, ρ, |r⃗1×r⃗2|)?

## Co-sign / dissent
- Theorem 1: Codex co-signs (`codex/REVIEW_2.md`, confirmed in `codex/REVIEW_3.md`); its lemmas (denominators of f, k;
  polynomial section for P; so(6) generation by hand) are cited in README §2.
- Theorem 2: Codex dissented from the first proof (`codex/REVIEW_2.md` §1: the collinear residues vanish on L = 0;
  Claude's checker found the same independently). After the double-pole repair Codex co-signs with corrections
  (`codex/REVIEW_3.md`: generic nonisotropic fibres only, smooth locus at E = 0, local-ring form of the argument);
  README §3 now states the argument in that form.
- Open question 1 answered: yes, parity projectors only (Codex's operator P_L(K), README (3.1) solution c′).
- Open question 2: 𝔽₆ = ℂ(q)(r1, r2, r12, ρ, w3); arbitrary analytic coefficients at all orders remain open.
