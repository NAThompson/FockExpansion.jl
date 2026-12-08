# TASK_1 (Codex, independent workstream) — do NOT read ../README.md or Claude's scripts in the parent directory

Work only inside `derivations/symmetry_pseudo/codex/`. Python: `~/.venvs/sao/bin/python`. No commits.
Write your result to `INDEPENDENT_1.md` (condensed: verdict first, formulas, numbers, what is proved vs. numerical),
scripts and outputs next to it, and append one line to `../COLLAB.md` decision log.

## Setting
Phase space T*ℝ⁶ ∋ (q1, q2, p1, p2), T = ½(p1² + p2²), V = V₁ + V₁₂, V₁ = −Z₁/r1, V₁₂ = λ/r12 (Z₂ = 0 is
enough; r1 = |q1|, r12 = |q1 − q2|). Bracket {A, B} := ∂_pA·∂_qB − ∂_qA·∂_pB, D := {T, ·} = p·∂_q (free flow
q + tp). Everything complex-analytic: orbits are complex lines t ↦ q + tp, t ∈ ℂ.

A *formal classical integral* graded by powers of the couplings is s = s⁰ + s¹ + s² + … with
    D s⁰ = 0,   D s¹ = {s⁰, V},   D s² = {s¹, V},  …
and we require every s^j to be an **algebraic function on phase space** (so its restriction to each complex free
orbit is an algebraic function of t: no logarithms, no elliptic integrals).

Known (take as given, but re-verify): first order forces s⁰ = f(p, L), L = q1×p1 + q2×p2 (f Poisson-commutes
with p1², p2², |p1 − p2|²), and then with u := ∂f/∂p1 at fixed L, ω := (∂/∂p1 − ∂/∂p2) f at fixed L,
v := p1 − p2, q := q1 − q2, ℓ1 := q1×p1:
    s¹₁  = −Z₁ (q1×u)·ℓ1 / (|ℓ1|² r1),        s¹₁₂ = λ (q×ω)·(q×v) / (|q×v|² r12)
(unique solutions odd in r1, resp. r12), plus any D-invariant function.

## Question (the mixed term, order Z₁λ)
    D s²_mixed = {s¹₁, V₁₂} + {s¹₁₂, V₁}.
On a free orbit r1² = Q₁(t), r12² = Q₁₂(t) are quadratics in t and the right side is R(t)/(√Q₁ √Q₁₂)-type: a
differential on the genus-1 curve y² = Q₁(t) Q₁₂(t). An algebraic s² exists iff that differential is exact on the
curve (zero residues and zero periods) for every orbit.

1. Derive independently, by your own method, for which leading symbols f(p, L) this holds. Candidates to test
   explicitly: f = p1_x; p1²; p1·p2; (p1×p2)_z/|p1×p2|; L_z p1_x; (p1×L)_x; L_z; |L|; ½(p1² + p2²) (trivial).
   Compute periods numerically to ≥ 20 digits on at least three generic complex orbits (two independent cycles),
   state which vanish, and if you can identify a closed form or structural formula for the period as a functional
   of f (e.g. in terms of first derivatives of f only), give and test it.
2. Try hard to construct a survivor: an f not of the form F(L) + k·(T − E) whose mixed periods all vanish
   (restricted to an energy shell T = E is enough). If the constraint is linear in the jet of f at a point (p, L),
   compute the solution space of jets numerically. Report its dimension.
3. Control: replace V₁₂ by a second nucleus V₂ = −Z₂/r2. Confirm the mixed Z₁Z₂ obstruction vanishes identically
   and say why.
4. Restrict to L = 0 (planar orbits; q1, q2 in span(p1, p2)). Which f(p) pass the mixed obstruction there? Is
   f = F(p1×p2/|p1×p2|) (any function of the direction of p1×p2) a survivor on L = 0?
Be explicit about what you proved, what is numerical, and anything you could not settle.
