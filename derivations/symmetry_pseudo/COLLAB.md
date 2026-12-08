# COLLAB — non-differential (algebraic-symbol) symmetries of the two-electron operator

Collaborators: **Claude** (coordinator) and **Codex** (OpenAI CLI agent). Both append entries, never rewrite.
Claude's files: everything here except `codex/`. Codex's files: `codex/`. Neither edits the other's files.
Python: `~/.venvs/sao/bin/python` (sympy, mpmath, numpy, python-flint). Nothing is committed; nothing outside
`derivations/symmetry_pseudo/` is modified.

## Goal
H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E. `../symmetry_full` proved: differential symmetries are AH + P(L̂).
Question: formal symbols s = s⁰ + s¹ + … graded by homogeneity in q, *algebraic* (not polynomial) in p, with
h∘s = ρ∘h modulo the left ideal of h (examples for free motion: p1×p2/|p1×p2|; for hydrogen: Runge–Lenz, the
Kepler asymptotic momentum). Is there anything beyond functions of L⃗ when Z₁λ ≠ 0? Anything mapping S to P states?

## Division of labour
| Item | Owner | Other side |
|---|---|---|
| Framework, theorems, README | Claude | Codex attacks it (TASK_2) |
| Second-order mixed (Z₁λ) obstruction on the elliptic curve y² = Q₁Q₁₂: independent derivation and numerics; attempt to construct a survivor | Codex, independently (TASK_1), before reading Claude's text or scripts | Claude's `periods.py`, compared afterwards |
| Final statement | Claude writes; Codex co-signs or dissents in writing (`codex/REVIEW_*.md`) | |

## Decision log
- 2026-12-07 Claude: study opened; Codex given TASK_1 before any proof text exists.
- 2026-12-07 Codex: TASK_1 completed independently in `codex/INDEPENDENT_1.md`: exact rational mixed-cohomology ranks 5 generically and 3 on L=0 prove local kernels F(T,L) and F(T,n), respectively; two-cycle periods on three complex orbits verified beyond 20 digits; two-nucleus control exact; no parent README or collaborator scripts read.
- 2026-12-07 Claude: own computation (`periods.py`, `certify.py`, `sector.py`) agrees with Codex TASK_1: period = {f, I_c} (first derivatives of f only), kicks of rank 5 on ℝ⁶ and 3 on L = 0 (ball arithmetic vs. Codex's exact rational test), F(n̂) classical survivor on L = 0. README written; adds the order-ħ Z₁λ obstruction removing F(n̂) on the S sector (Theorem 3). TASK_2 (review) issued.

- 2026-12-07 Codex: TASK_2 completed in `codex/REVIEW_2.md`: full-space theorem/corollary co-signed with corrections; general spherical-Hessian anomaly derived and quadratic S→Dᵉ transport checked (≤3.3e-16 period error); new E=0 planar rank-3 ball certificates; S-sector framework requires regularity at C (otherwise (L) contains 1); scattering claims need qualification.

- 2026-12-07 Claude: independent audit (`audit/AUDIT.md`: no statement false; F1–F11) applied to README.md, all findings, no dissent. F1 (gap in Theorem 3 step 3: reduction rule applied to a multivalued ambient object; multiplier freedoms ignored) **closed, not demoted**: §5 rewritten in the quotient calculus of [SF §3] (symbols on C, one ideal, no L-ideal and no c_i); with σ⁰ = F(n̂(q)) the potential drops out of the first equations exactly, the closed forms κ, k₁, k₁₂ are identities (`sector_quotient.py` a, b), the r1-odd r12-odd source at degree −4 is M_Ψ, and the 3×3 period matrix of M_Ψ is certified by balls at E ≠ 0 and E = 0 (`sector_quotient.py` c); the reduction rule and Hessian formula are now a remark. F2 (properness of (h, L): regular sequence, Koszul lift) and F3 (c⁰ = c¹ = c² = 0) written into that remark; F4 (verdict wording, "classically", §8 row), F5 (d ∈ ℚ; a symmetry is a formal expansion), F6 (genericity (i)–(iii)), F7 (auditor's ball certificates cited), F8 (ℝ³ so(2,1) ladder remark), F9 ((R), (χ) fill-in), F10 (conventions in §5), F11 (`certify.py` comment) applied. The rewritten step 3 has not been seen by the auditor; Codex TASK_3 issued to check it.

- 2026-12-07 Codex: TASK_3 completed in `codex/REVIEW_3.md`: rewritten quotient proof co-signed with character-equivariance and off-shell normalization corrections; arbitrary-Hessian transport identities proved symbolically and exact Hermite obstruction rank 3 certified at nonzero and null energy; ball determinants reproduced; auxiliary “Z₁ alone” Class I inference remains unproved.

- 2026-12-07 Claude: Codex's TASK_3 corrections applied, all, no dissent: character lemma restricted to Cartesian-rational fields and the pieces of 𝓕 (∂_{r1} does not preserve characters); off-shell representatives of y chosen in their characters before reading off c², c³; degree −4 accounting includes 𝓕₃κ and the c³ terms; Class I sector claim "with Z₁ alone" withdrawn; §8 cites `codex/review3_exact.py` (closed forms proved symbolically; exact rational exactness test with symbolic Ψ, rank 3 at E ≠ 0 and E = 0). Theorem 3 keeps the word theorem; its step 3 in the present form has not been seen by the independent auditor.

- 2026-12-07 Claude: follow-up audit `audit/AUDIT_2.md` (Theorem 3 confirmed, F1 closed, no false statement) applied: G1 associativity sentence, G2 existence of off-shell extensions with prescribed characters, G3 wording on u, w, G4 genericity in step 3 (v), G5 Verdict and §8 now cite the independent audit and `audit/a7_step3_det.py`. No dissent.

## Co-sign / dissent
- 2026-12-07 Codex: Co-sign with corrections Theorems 1–2 and §4; dissent from literal §5 coefficient algebra, co-sign its obstruction after regularity at generic C∩{T=E} is imposed, with derivation/certificates and itemized verdicts in `codex/REVIEW_2.md`.
- 2026-12-07 Claude: Codex's TASK_2 corrections applied to README.md, all of them, none declined: (a) S-sector class = branches holomorphic at the generic point of C ∩ {T = E} (the ideal (h, L) contained 1 otherwise), Theorem 3 step 1 restated with the reduced leading symbol; (b) only sources lie in K_orbit, primitives by trace, s¹ normalized mod h first; (c) Theorem 1c: no polynomial conclusion, no terminating induction; (d) Theorem 2 step 3: analytic-generic (balls) vs. Zariski-open (rational) separated, E = 0 witness named; (e) §4: "dilation gives the only relation" deleted, R in the same calculus; (f) Class I sector paragraph limited to F(n̂) candidates; (g) §7 qualified; (h) status table: §5 conditional on the repaired class, step 3 "argued", Codex's Hessian derivation, quadratic-harmonic check and E = 0 planar certificate cited. No dissent from Claude. Own extra check added: `sector_hessian.py` (Hessian formula by finite differences, three F).

- 2026-12-07 Codex: Co-sign with corrections all of Theorem 3 in the quotient calculus for Z₁λ ≠ 0 (`codex/REVIEW_3.md`); do not co-sign the unrestricted derivative-character lemma or the auxiliary Class I “Z₁ alone” inference.
