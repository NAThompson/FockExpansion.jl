# TASK_1 (Codex, independent workstream) — do NOT read ../README.md or Claude's scripts in the parent directory

Work only inside `derivations/symmetry_dressing/codex/`. Python: `~/.venvs/sao/bin/python` (sympy, mpmath,
python-flint). No commits. Write your result to `INDEPENDENT_1.md` (condensed: verdict first, formulas, numbers,
what is proved vs. numerical vs. not settled), scripts and outputs next to it, and append one line to `../COLLAB.md`
(decision log). You may read the rest of the repo (e.g. `../../symmetry/fock_resonance.py`, `../../pekeris_fock`,
`src/`) for conventions and known Fock data.

## Setting
H = −½Δ₆ + V − E on ℝ⁶ ∋ (q1, q2), V = −Z₁/r1 − Z₂/r2 + λ/r12, ρ² = r1² + r2². Grading by homogeneity in q:
Δ has degree −2, V degree −1, E degree 0. Formal solutions at the triple collision:
ψ = Σ_k Σ_p ρ^k (ln ρ)^p ψ_kp(ω), ω ∈ S⁵ ("Fock solutions"), in the class regular at the two-body coalescences
(state precisely which class you use and why it is the right one).

A *dressing* is a linear map Φ = 1 + Φ¹ + Φ² + … (Φ^j raises the degree by j, possibly with logs) from harmonic
polynomials h on ℝ⁶ (Δh = 0; E treated perturbatively) to Fock solutions: HΦh = 0, Φh = h + higher degree.
For S₀ in the conformal algebra of Δ₆ (translations, so(6), dilation, special conformal) the *dressed symmetry* is
Φ S₀ Φ⁻¹ on Fock solutions. ∂/∂q1 maps S-wave harmonic polynomials to P° ones, so its dressing is a local S → P°
map on helium Fock solutions.

## Questions
1. Construct Φ¹ and Φ² explicitly on the S sector (h = 1; h = q1·q2; if cheap r1² − r2²) and on the P° sector
   (h = q2 and h = q1, one Cartesian component), for general (Z₁, Z₂, λ, E). Φ¹ in closed form. Φ²: the
   coefficient of ρ^{n+2} ln ρ as an element of the space of harmonic polynomials of degree n + 2 of the right
   sector, separated by coupling pairs (Z₁², Z₁Z₂, Z₂², Z₁λ, Z₂λ, λ², E), to ≥ 20 digits and in closed form if you
   can; the log-free part of Φ² in closed form wherever possible (which coupling pairs stay in the ring
   ℚ[q][r1, r2, r12]?), and for the remaining pairs in whatever representation you can verify (pointwise numerics
   with a residual check of the equation would be ideal). Reproduce Fock's −Z(π−2)/(3π)(r1·r2)ln(r1²+r2²) as a
   control.
2. Describe the freedom in Φ (what can be added, at which degrees), and say which features of Φ are independent
   of it. Is there a choice with no logarithms? With logs of bounded power? Describe Φ as an operator: what does
   its dependence on the degree n look like if n is continued to a complex number s (Mellin variable) — poles,
   their orders, where the logs come from.
3. Compute the dressed ∂/∂q1 applied to the S-wave Fock solution with harmonic content h = 1 + c₂ q1·q2 + O(4)
   (c₂ a free constant), through the ρ³ ln ρ term of the image, and verify that the image solves the equation in
   the P° sector to that order (exactly where possible, numerically to high precision otherwise). Be critical: how
   much of this verification is tautological?
4. Controls. (a) Hydrogen (ℝ³, V = −Z/r): Φ in closed form; the dressed gradient Φ∇Φ⁻¹ and dressed special
   conformal generators on regular solutions at fixed E: are they simpler than Φ (finite order in Z? differential
   operators with coefficients depending on l?), and how are they related to the Runge–Lenz vector? (b) λ = 0
   (two nuclei in ℝ⁶): are there logs? closed form? (c) free (V = 0, E ≠ 0).
5. The real question: is any dressed generator outside so(3), for helium (Z₁λ ≠ 0), structurally simpler than Φ
   itself (closed form, truncation in the couplings, log-free, differential on fixed-(L, parity) sectors)? Does
   the dressed algebra close, and is that more than a tautology? Find something — an invariant, an obstruction —
   that distinguishes helium from the hydrogen and λ = 0 controls independently of the freedom in Φ, or argue that
   there is none. Could dressed ∂/∂q1 be used to generate P-state Fock coefficients from S-state ones?
Be explicit about what you proved, what is numerical, and anything you could not settle.
