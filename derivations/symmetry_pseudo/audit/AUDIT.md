# Independent audit of `derivations/symmetry_pseudo/README.md`

2026-12-07. Auditor: a separate Claude agent that wrote none of the audited text or code. Nothing outside this
folder was edited; nothing imported from the parent folder (`core.py` is written from scratch; the only parent
artefacts used are *numbers* printed in `out_periods.txt` / `out_certify.txt`, for comparison).
Words used below: **re-derived** = I did the derivation or computation myself; **read** = I read it and found no
error, but did not redo it.

## Verdict

| statement | verdict |
|---|---|
| Framework §1 (ℝ⁶: calculus, shell regularity, left ideal, 𝔉[G]) | **holds**; two wording corrections (F5, F6) |
| Theorem 1a (B1 in Class II) | **holds** (re-derived) |
| Theorem 1b (first-order extension, formulas) | **holds** (re-derived from the logarithmic primitives, 40 digits, generic couplings) |
| Theorem 1c (Class I) | **holds**; (R), (χ) are fillable, fill-in given in F9 (re-derived); the [SF §2 B2] divisor step itself: read |
| Theorem 2 | **holds**, computer-assisted in step 3. Steps 1, 2, 4 re-derived; step 3 re-certified with independent code, directly on the period functional (new rigorous certificate, F7) |
| Corollary §4 | **holds** (re-derived). The last step ("a_j varies on M_E") is essential: without it the statement is false, and the known exception is exactly what the argument finds (F8) |
| §5 framework (repaired sector class) | **holds with one addition**: properness of the ideal (h, L) is asserted, not shown; the missing argument is short (F2) |
| Theorem 3, steps 1–2 (leading symbol f(p); f = F(n̂); no S → P°) | **holds with corrections**: fillable to the standard of Theorem 2 (F3); rank 3 re-certified |
| Theorem 3, step 3 (F constant; no S → Pᵉ, S → D, …) | **gap**. No error found and every number checks (now for an arbitrary Hessian tensor, not three F's), but what is on the page is a derivation of a formula by a rule applied to an object outside the symbol class, plus numerics. It is not a proof (F1) |
| Status table §8 | honest row by row; three lines elsewhere say more than the table (F4) |

**Does Theorem 3 deserve the word theorem?** Not as a whole. The S → P° half (steps 1–2) does, once F2 and F3 are
written in. The F(n̂) half (step 3) is a well-supported claim: I could not break it, and I extended the numerical
evidence, but the two things a proof needs — the exact reduced equation at order ħ on C, and a proof (not a
quadrature) of the period formula — are not there. Suggested name until then: "Theorem 3 (S → P°)" and
"Claim 3′ (F(n̂))", or "Theorem 3, step 3 computer-verified at sample points".

No statement of the README was found to be false.

## Findings

**F1 — proof gap (statement-level for Theorem 3). §5, Theorem 3 step 3.**
What is written: the ambient classical series with leading symbol F(π̂) "has monodromy {F, I_c} = Σ b_iL_i" at
order Z₁λ, and the reduction rule b_iL_i ≡ −(i/2)X_ib_i is applied to that monodromy. But the classical s² with
that monodromy is multivalued in every neighbourhood of C, so it is not a symbol of the sector class, and the
rule (a statement about elements of the algebra) is being applied outside the algebra. "Reduction commutes with
continuation" is the missing lemma, not a remark. Likewise "nothing else of the same degree and character can
cancel" discusses the Moyal *commutator*, free additions and other characters, but not the two multiplier
freedoms of the sector problem (ρ − s, and the coefficients c_i of h⋆s − ρ⋆h = Σ c_i⋆L_i), which do produce
terms linear in ħ.

*Is it fillable?* I believe yes, and more simply than on the page, in the q-representative:
1. On S states the multiplication operator F(n̂(q)) satisfies H(Fψ) = F·Hψ − ½(Δ_qF)ψ exactly (∇F is vertical,
   ψ invariant). So take s⁰ = F(n̂(q)) (equal to F(π̂) on C). It has *no* classical corrections at any order in V
   ({F(n̂(q)), V} = 0 and n̂(q) is conserved on C by the full flow), and the whole order-ħ problem is one scalar
   transport equation on C, exact in the couplings:  X_h s₁ = (i/2) Δ_qF(n̂(q))  on C ∩ {h = 0}. This is [SF §3]'s
   "the potential does not occur", in the quotient calculus where there is no ideal ambiguity.
2. Expanding in V: Dκ = (i/2)Δ_qF, D k_j = {κ, V_j}, D k_mix = {k₁, V₁₂} + {k₁₂, V₁}; brackets with V are tangent
   to C. Homogeneous additions: g¹ (degree −1) must pass the residue test at the next degree, because {κ, V_j} is
   exact (k_j exists), so {g¹, a_j} = 0, g¹ = g¹(p), impossible in degree −1; g² only adds single-character
   sources. Mixed character χ₁χ₁₂ at degree −3 forces one ħ and one each of Z₁, λ. So the mixed source is exactly
   {k₁, V₁₂} + {k₁₂, V₁}.
3. Everything is linear in the three components of Φ := ∇²_S F(n̂), which are constant on a planar orbit:
   κ = (i/2NP)[−Φ(ε₁, n×q2) + Φ(ε₂, n×q1)], k₁ = (i/2P²)Φ(ε₁, ε₁)B₁/(ℓ1² r1),
   k₁₂ = −(i/2P²)Φ(ε₁−ε₂, ε₁−ε₂)B₁₂/(|q×v|² r12) (Codex's formulas), and
   ∮_c D k_mix dt = (i/2P²) Σ_jk H_jk Φ(ε_j, ε_k).

`a4_sector.py` checks 1–3 for an **arbitrary symmetric Φ** (three independent components separately), on four
orbits each at E ≠ 0 and at a null p of my own: (0) Δ_qF(n̂(q)) = [Φ(q1×n, q1×n) + Φ(q2×n, q2×n)]/N² to 10⁻³⁰
(four F, one non-polynomial); (1), (2) to 3·10⁻²⁹; (3) to relative 10⁻¹⁶ or better, limited by my finite-difference Hessian. So
the README's Hessian formula and its sign are right for general F, not only for n̂_m, n̂_xn̂_y. What remains
unproved: item 3's period formula (numerical; it is an exactness statement on y² = Q₁Q₁₂ and could be certified
with Codex's rational exactness test, with Φ symbolic), and items 1–2 need writing.
*Minimal fix:* either write 1–2 and certify 3, or rename as above and replace "its monodromy … is that of
{F, I_c}" by "heuristically"; keep the status row "argued".

**F2 — proof gap, fillable. §5, "Sector class".** After the repair the README still does not show that the left
ideal (h, L₁, L₂, L₃) is proper, nor that "≡ 0" means what step 1 uses (leading symbol vanishes on C ∩ shell).
Argument (re-derived): at a generic point of C ∩ {T = E}, (T − E, L₁, L₂, L₃) have independent differentials
(dL has rank 3 in dq for π ≠ 0; dT has no dq part), so they form a regular sequence in the ring of germs and
their syzygies are Koszul. The Koszul syzygies lift to ⋆-identities with lower-degree remainders in the ideal:
L_i⋆h = h⋆L_i exactly (L_i quadratic, h rotation invariant) and L_i⋆L_j − L_j⋆L_i = iε_ijk L_k. Hence any element
of the ideal can be rewritten with multipliers whose leading terms do not cancel, its leading symbol lies in
(T − E, L), and gr(algebra/ideal) = germs of functions on C ∩ shell. In particular 1 is not in the ideal, a
symbol is ≡ 0 iff recursive restriction to C ∩ shell gives 0, and the degree of a reduced leading symbol is well
defined. I found no further way to trivialise either ideal (ℝ⁶: the leading symbol of a∘h is a⁰(T − E); e.g. the
resolvent symbol (h + c)^{-1}, c ≠ 0, is in the class and is ≡ 1/c, as Theorem 2 requires).
*Fix:* add these four lines to the ▸ paragraph.

**F3 — proof gap, fillable. §5, Theorem 3 step 1 ("as in [SF §3]").** [SF §3] is a quotient calculus for
differential operators; here the equations are taken modulo a ⋆-ideal and the corrections −(i/2)Σ{c_i, L_i} have
to be shown absent at the orders used. They are (re-derived): ρ is defined modulo Σ e_i⋆L_i (because
e_i⋆L_i⋆h = e_i⋆h⋆L_i), so take ρ⁰ = s⁰, c⁰ = 0; extend s⁰|_{C∩shell} (constant on orbits in C) as F(p, M), then
Ds⁰ = 0 identically, ρ¹ = s¹, c¹ = 0, and the first-order equation on C ∩ shell is the ℝ⁶ one restricted to orbits
in C, with no reduction term. B1 on C follows (brackets with V_j and a_j are tangent to C and do not depend on
the extension; the shears span the fibre): s⁰|_C = f(p), degree 0. Now change the representative to s⁰ = f(p)
(the difference is in the ideal) and take the explicit s¹ of Theorem 1b: the degree d − 2 equation holds
identically off C and off the shell, so c² = 0 as well, and the mixed part of the degree d − 3 equation on C ∩ shell
is again the ℝ⁶ one restricted to orbits in C. Then step 2 ({f, I_c} = 0 on C, rank 3) is at the standard of
Theorem 2. *Fix:* write this paragraph into step 1.

**F4 — wording; three sentences say more than §8 does.**
(a) Verdict, first sentence, "and none that maps S states to P states": true to the README's own standard only
for P° (see F1); move the qualification into the sentence.
(b) §2 "Hydrogen control … All f(p, ℓ) extend to all orders: f(p∞, ℓ)" and Verdict "everything survives (two
Runge–Lenz vectors, two asymptotic momenta)": these are *classical* statements (Poisson brackets; `calculus.py`
5 checks D s² = {s¹, V} only). No order-ħ term of p∞ is computed anywhere; §7 says so, §2 does not. Insert
"classically". (c) §8 last-but-three row "Theorem 3 … holds": "holds" → "S → P°: certified; rest: argued".

**F5 — wording. §1 "Formal symbols": d ∈ ℤ and integer steps.** A function algebraic in (q, p) has a Puiseux
expansion at q → ∞ with exponents in d − (1/N)ℕ, so the class as defined does not contain all algebraic total
symbols. Nothing breaks: h has integer degrees, so the residue classes of the degree mod ℤ decouple and each is
a symmetry on its own; d ∈ ℚ changes no proof (F(L) homogeneous of degree d ∈ ℚ). *Fix:* "d ∈ ℚ, steps 1 (classes
mod ℤ decouple)".
Related, for priority 1 ("does a symmetry act on anything?"): no, and the README does not claim it. A symmetry is
a formal expansion at spatial infinity; even for a differential operator with coefficients in 𝔽₆ only the
expansion is seen, and for non-polynomial symbols no operator, domain or convergence is involved. This is the
right generality for a *negative* result (any operator calculus in which exact algebraic symbols have such
expansions is covered), but Theorem 1b, the "first-order symmetries", and "maps S states to P° states (e.g. p1)"
are statements about formal symbols only. One sentence saying this in §1 would prevent misreading.

**F6 — wording. Theorem 2 step 3, genericity paragraph.** "a minor that is non-zero at one point is non-zero off
a proper analytic subset of the connected regular parameter family" is loose: the cycle c has monodromy, the
determinant lives on a cover, and the projection of its zero set need not be analytic. None of this is needed.
What the proof needs is: (i) the determinant is ≠ 0 on an open neighbourhood U of the witness (continuity);
(ii) the finitely many algebraic s⁰, s¹, s², ρ^j continue along a path in the irreducible shell from their base
point into U, and the graded identities continue with them; (iii) d_pf = 0 on an open set gives d_pf = 0 for that
branch. One witness per case (E ≠ 0 by the scaling K(q, μp) = μ⁻³K(q, p), which I confirmed to 4·10⁻²⁹; E = 0
separately) is then enough. *Fix:* replace the two "genericity in two senses" sentences by (i)–(iii).

**F7 — status. §8 row "Theorem 2 step 3": the caveat can be removed.** The README's ball certificate encloses
det ∂_q∮J, with J the closed form of the integrand of I_c ("second form", one line of derivation) from
`periods.py`; the link to the period functional of the theorem is the step-2 identity. `a6_ball.py` certifies the
functional itself: K_i = ∮_c({s¹₁, V₁₂} + {s¹₁₂, V₁})dt for f = i-th momentum, s¹_j differentiated from the logs by
my own chain-rule code, enclosed with `acb.integral`. Results: at both `certify.py` points my enclosures contain
the README's values (0.0383547887 + 0.0071635372 i; −6.935181·10⁻¹⁰ − 4.643742·10⁻¹⁰ i; second minors likewise);
at two points of my own (E ≠ 0 and a null p) the 5×5 determinants exclude 0. `a6b_ball_planar.py`: on C the
in-plane kicks of three orbits have 3×3 determinants excluding 0 at E ≠ 0 and at an exact null p of my own;
normal components exactly 0. So the rank statements no longer rest on the unreviewed integrand code nor on the
closed form of I_c. (Remaining trust: python-flint, sympy differentiation, and my 150 lines.)

**F8 — remark, no change of statement. §4.** I looked for a counterexample and found the place where the proof
is sharp. For one electron (ℝ³) a = p² = 2E is constant on the shell, the argument only gives
2(Z′ − Z)/√(2E) ∈ iℚ, and this is attained: with E = −κ²/2, D = q·∇ − κr + Z/κ + 1 (first order, coefficients
in ℂ[q, r], not in {AH}) satisfies H_{Z+κ} D = R H_Z (so(2,1) ladder; `a5_controls.py`: operator identity exact on
test functions; D e^{−Zr} = 2(1 − Zr)e^{−Zr}; the graded equation D d⁰ = −i(V′ − V)d⁰ holds on the shell with
residues ∓2i). In ℝ⁶ each of a, b, |v|² varies on M_E, so the corollary stands, "no hypothesis on the couplings"
included. The cases the task asked about are handled correctly: d⁰ ≢ 0 on the irreducible shell implies d⁰ ≢ 0
on the generic orbit; zeros of d⁰ on an orbit are integer residues of dlog d⁰ at finite places and do not touch
the places over t = ∞; for E′ ≠ E the recursion terminates for differential operators by [SF]'s reduced form (a
non-zero remainder of degree ≤ 1 in one momentum cannot vanish on the quadric) and is a formal statement in
Class II. *Optional fix:* add the one-electron example as a remark; it shows the last line of the proof is the
content.

**F9 — proof gap, filled. Theorem 1c, properties (R) and (χ) ("justified in outline").** Fill-in (re-derived):
(χ) well defined: if Σ a_i(q) b_i = 0 with b_i(p, L)/(T − E)^n constant on every free orbit, restrict to a generic
orbit, where the five radicals of 𝔽₆ stay independent (roots of Q₁, Q₂, Q₁₂, ρ², |q1×q2|² simple and distinct);
each character component vanishes on each orbit, hence identically. Regular on the shell: the component is an
average of continuations of s along loops *in a shell orbit* around one root of one radical; p, L and all b_i are
constant on the loop, and s is holomorphic near it. (R): in coordinates (τ = T − E, p′ ∈ M_E) the Taylor
coefficients in τ of b_i(p, L(q, p)) are sums of (polynomial in q) × (derivative of b_i at (p′, L)), again of
separated form; so after the principal parts cancel, the restriction to the shell is Σ a′(q) b′(p′, L) with
exceptional set {G(q) = 0} ∪ {B(p, L) = 0}. The use of [SF §2 B2] then goes through for a branch: at fixed (p, L)
the leaf meets {ℓ1·ℓ1 = 0} in two planes with ℓ1 = n_± on distinct null lines of p1^⊥ (they differ by a multiple
of the non-null π), the shear q1 ↦ q1 + αp1 gives (p1×u)·n_± = 0, so p1×u = 0. (Irreducibility and dominance of
the divisor: read in [SF], not redone.) *Fix:* optional; cite this.

**F10 — wording. §5 mixes two conventions.** §1–4 use the left calculus, §5 "Weyl calculus below", and the
closed forms k₁, k₁₂ of check (ii) are in the q-representative, where the two conventions agree to the order
used (F(n̂(q)) has no p-dependence). Say so; in the p-representative the order-ħZ₁ term differs between the two.

**F11 — trivia.** `certify.py`: the comment on the null point ("p1 = (3,4,0), p2 = (0,0,5i)") does not describe
the point used, (3, 4, 0, 1+2i, 2−i, 5i), which is null and generic.

## What I verified, and how

Scripts in this folder, `~/.venvs/sao/bin/python X.py > out_X.txt`. `core.py`: Poisson brackets with the
radicals R_j, √α_j and the logarithms kept as symbols and a hand-written chain rule; periods by the trapezoid
rule on a confocal ellipse (30 digits, n·μ ≥ 80) with r12 followed by continuity; no formula of the README is
typed in except where it is the thing being tested.

| item | how | result |
|---|---|---|
| graded equations of h∘s = ρ∘h to degree d − 3; §4's first-order equation | re-derived by hand | as in README |
| Thm 1a: residue at t = ∞ = (Z₁/2){F, a}/a^{3/2}; sign-independence over the 8 places; cover/ramification argument | hand; `a1` numerically for an F(p, M) with {F, a} ≠ 0 | 3·10⁻⁴¹ |
| Thm 1b: D W_j = V_j; {f, W_j} = closed forms (4 f incl. non-rational, Z₁ = 7/3, λ = −5/4); logs cancel; full first-order equation off the shell incl. (i/2)Δ_qf B₁/a; Runge–Lenz | `a1`, from the logs | ≤ 10⁻³⁸ |
| Thm 2 step 1: trace argument; which terms carry χ₁χ₁₂; g(p, M) and quantum terms cannot enter | hand | holds |
| Thm 2 step 2: Jacobi identity; log of W₁₂ single valued on c (its argument has no finite zero or pole: B₁₂² − |v|²r12² = −|q×v|²); ∮{f, ·} = {f, ∮·} (flows of f and T commute off the shell) | hand | holds |
| period = (u, w)·K for f with Hessian and L-dependence, source built from the logs | `a2` §4 | ≤ 2·10⁻²⁷ |
| README's closed form of I_c | my direct K vs `out_periods.txt` K (= ∂_q∮J) | 13 digits (all printed) |
| Thm 2 step 3: K·p = 0, rank 5 | `a2`: `certify.py` points (determinants agree to 12 digits up to orientation), 3 points of my own (real p, complex p, null p), 7 orbits each | σ₅/σ₁ ≥ 2·10⁻⁴, σ₆/σ₁ ≤ 3·10⁻³¹ |
| same, rigorous | `a6_ball.py` (F7) | all determinants exclude 0 |
| scaling in E | `a2` §3 | 4·10⁻²⁹ |
| Thm 2 step 4: Weyl G(L) converted by exp(−(i/2)∂_q·∂_p) commutes with h in the README's composition, T- and V-parts separately, three orders; polynomial G and G = 1/L_z | `a3_weyl.py` | ≤ 10⁻²⁷; opposite conversion sign fails at O(1) |
| §4 | hand; `a5` (F8) | holds |
| b⋆L_i = bL_i + (i/2)X_ib − (1/4)(∇_q×∇_p)_i b, exactly (L_i quadratic) | hand | first-order rule as in README |
| n̂ exact classical integral on L = 0 | hand (central forces keep planar motion planar) | holds |
| Thm 3: Δ_qF(n̂(q)); Dκ; Dk_j; mixed period vs Hessian formula for arbitrary Φ; K_n = 0, in-plane rank 3; det H ≠ 0; E ≠ 0 and E = 0 | `a4_sector.py`; rank also `a6b` (rigorous) | see F1 |
| Hydrogen p∞: {h, p∞} = 0, |p∞|² = p² − 2Z/r, p∞ → p | `a5` | 10⁻³¹ (classical only) |

**Controls of my own that had to fail, and did** (`a2` §5, `a5`):
(a) repulsion replaced by a second nucleus, f with ∂²f/∂p1∂p2 ≠ 0 so that the mixed source is non-zero (|source|
≈ 7 on the contour): period 3·10⁻²⁸. (b) relative Coulomb + centre-of-mass Coulomb (separable, both terms depend
on q1 and q2, nothing structural in the code): source ≈ 2–4, period ≤ 10⁻²⁸. Same code, same orbits, helium:
periods O(10)–O(10³), rank 5. (c) deliberately wrong sign of s¹₁₂: K·p = 22 instead of 10⁻²⁷. (The rank stays 5
there: the mutation is the linear change ω ↦ −ω and moves the kernel to (p1, 2p1 − p2); it is a test of K·p = 0,
not of the rank — `a2b`. Structure seen on the way: K = K_a(u) + K_b(u − w) with K_a, K_b each of rank 3.)
(d) opposite Weyl-to-left conversion sign: commutator O(1). (e) §4 in ℝ³ (F8): the method lets the true
intertwiner through.

**Not done.** [SF §2 B2] irreducibility of the divisor and the so(6) generation (read only). Codex's rational
exactness test (not rerun; not needed after F7). A rigorous enclosure of the normal Hessian determinant (mine is
30-digit quadrature plus central differences; the README's ball value stands on `periods.py`). The second cycle.
The Class I sector paragraph beyond the k₁ formula. §7 (motivation). `a3` for a third G, √(L·L): abandoned, the
symbolic derivatives did not finish.
