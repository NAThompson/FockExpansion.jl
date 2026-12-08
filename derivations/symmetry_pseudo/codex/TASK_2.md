# TASK_2 (Codex) — attack ../README.md

Now read `../README.md` and Claude's scripts/outputs (`../periods.py`, `../certify.py`, `../sector.py`,
`../calculus.py`, `../out_*.txt`). Write `REVIEW_2.md` in this directory: for each of Theorem 1 (a, b, c),
Theorem 2 (steps 1–4), the Corollary (§4), Theorem 3 (steps 1–3), the Class I sector paragraph, and the framework
items marked ▸ in §1 — **co-sign, co-sign with corrections, or dissent**, with reasons. Then append one line to
`../COLLAB.md` (decision log) and one line under "Co-sign / dissent".

Priorities (most doubtful first):
1. Theorem 3 step 3: the reduction rule g = Σ b_i L_i ≡ −(i/2) Σ X_i b_i modulo the left ideal of (h, L) at order ħ;
   the claim that the reduced symbol's monodromy at order ħ Z₁λ is that of {F(n̂), I_c}; the Hessian formula
   Σ X_i b_i = −(1/|π|²) Σ H_jk ∇²F(ε_j, ε_k). `../sector.py` 5 checks it end to end only for F = n̂_m. Check it
   independently for a second F (e.g. a quadratic harmonic n̂_x n̂_y, S → Dᵉ) by any method of your own, or find
   the error. Is "F constant" the right conclusion (∇²F = 0 on the sphere)? Is the uniqueness/degree-0 claim of
   step 1 right? Is anything missed at order ħ Z₁λ (other contributions of the same order and character)?
2. Theorem 2: is "algebraic s² ⇒ all periods of the mixed component vanish" airtight (covers, traces, orbitwise
   characters, the role of g(p, M) and of the quantum terms)? Is the genericity/semicontinuity step right, including
   E = 0 and the scaling argument? Is Step 4 (formal series of Weyl symbols G(L)) right; does G(L) as a Weyl symbol
   really commute with H to all orders?
3. Theorem 1a: residue argument on covers; Theorem 1c: are properties (R), (χ) of Class I true as stated, and is
   B2 of ../symmetry_full/README.md §2 really applicable verbatim?
4. Corollary §4: the rational-residue argument; is the statement right for inactive couplings and in Class II?
5. Anything in §1 (framework) that is wrong or missing; the scattering paragraph §7 (citations are "recalled").
Be concrete: wrong formulas, missing hypotheses, sign errors, overstated status lines in §8. Exact or
high-precision checks where you can; put scripts and outputs here. No commits. Do not edit files outside `codex/`
except appending to `../COLLAB.md`.
