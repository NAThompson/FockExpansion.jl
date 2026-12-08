# Audit of `derivations/symmetry_dressing/README.md`

Independent audit (own code in this folder; nothing outside `audit/` touched; nothing committed).
Python: `~/.venvs/sao/bin/python`; Julia: `julia --project=<repo>`.

## 1. Verdict per claim

| claim | verdict |
|---|---|
| (a) N = ∂/∂ln ρ well defined, [H, N] = 0 exactly, N: 𝒮_H → 𝒮_H | **holds** (it is one line; class needs one sentence, F3) |
| (b) N_𝓗 = Φ⁻¹NΦ | **holds as stated** (README claims gauge independence only for R₂); what is invariant is spelled out in §3 below; the README does not say that every component beyond R₂ is gauge (F4) |
| (c) ladder ψ_{k,p}[h] = ψ_{k,p−1}[N_𝓗 h]/p | **holds**; it *is* the recursion (same equations, relabelled). Verified against the repo through ψ₄₁. It reproduces the repo's ψ₄₁ constants only in the sense that they **are** N₄1; the README never computes any part of N_𝓗 beyond R₂ (F1) |
| (d) R₂ tables, only Z₁λ, Z₂λ resonate, N = 0 for hydrogen / λ = 0 / free | **holds** (recomputed exactly with a different integrator; all five seeds identical) |
| (e) ψ_{2p,p} = R₂ᵖ1/p! | **holds, and is a theorem for all p** (degree counting); p ≤ 4 values recomputed, identical; ψ₈₄ now rests on two codes |
| (f) Proposition 2 | **holds** as stated in §4 (so(3)-equivariant Φ). **Verdict item 3 overstates it** ("for any choice of Φ"): false in the literal reading for non-equivariant Φ, explicit counterexample (F2) |
| H is a unit in the degree-completed generic-s Mellin calculus; H⁻¹S₀H = S₀ + H⁻¹[S₀, V]; θ_Φ = θ + H⁻¹(V − 2E) | **holds** (formal identities, re-derived) |
| Proposition 1 (Φ = FP of the Neumann series, pole order ≤ ⌊j/2⌋, freedom 1 + K) | **holds with one small gap** (vψ ∈ L² for ψ ∈ H²(S⁵): Hardy, F3) |
| Hydrogen: Φ = e^{−κr}₁F₁(Λ+1−Z/κ; 2Λ+2; 2κr), ladders, A = ∇_Φ Λ + K_Φ f(Λ) | **holds**; the Runge–Lenz identity is here proved symbolically in l (README: rational points, l ≤ 3) |
| λ = 0: log-free dressing to all orders (transmutation) | **holds, to all orders** (the recursion is never resonant; proof is complete as written) |
| Thread B: logs lift B1 | **holds** (Jacobi identity); "checked symbolically" should read "at one rational point" (F7) |
| Thread B: elliptic integrals lift Theorem 2 | **argued only**; the Verdict states it without the qualifier (F6) |
| Thread B: genus 5 at third order | **holds** (recounted: Riemann–Hurwitz and the 7 double-cover quotients, 0+0+0+1+1+1+2); needs Z₁Z₂λ ≠ 0, which the Verdict omits (F6) |
| Thread B: hydrogen p∞ = Dyson series from +∞ | wording matches the evidence (one orbit, two orders); not recomputed |
| §7 status table | honest, with the corrections F2, F5, F7 |

Nothing statement-changing was found in the mathematics of §§1–4. The two statement-level corrections are in the
Verdict paragraph (F2, F6). The main finding is about weight, not correctness (F1).

## 2. Is N useful?

Plainly: **N is a repackaging of the Fock recursion, not a new computational tool.** Concretely:

* [H, N] = 0 says only that H, written in (ρ, ℓ = ln ρ), has no explicit ℓ: the level-p coefficient equations are
  the level-(p−1) equations of another solution. The ladder is that sentence.
* Every number in N_𝓗 is a solvability projection that the recursion computes anyway, at the same cost:
  - degree-2 part R₂ = the first-log residue (Fock's coefficient, ψ₄₂, …): ring integrals, values in ℚ + ℚ/π;
  - degree-4 part N₄1 = **the harmonic part of ψ₄₁, i.e. the phase-14 constants** `psi41_harmonic_coefficients`
    (π, ln 2, Catalan, ζ(3)) plus the E term. It needs the k = 4 solvability of the *log-free* level, hence ψ₃₀
    and ψ₂₀. N gives no shortcut to it and the README does not compute it.
* Checked here (`a3_ladder.py`, `a4_psi41.jl`): with ψ₂₁ = R₂1, ψ₃₁ = Φ¹(R₂1), ψ₄₂ = ½R₂²1 from the ladder,
  - ψ₂₁, ψ₃₁, ψ₄₂ equal the repo's closed forms exactly;
  - the repo's ψ₄₁ satisfies the ladder's equation (Δ_S + 32)ψ₄₁ + 24ψ₄₂ = 2vψ₃₁ − 2Eψ₂₁: Z¹ and Z³ parts
    exactly, the Clausen part `psi41_z2` to 1e-15 at five points (ForwardDiff Hessian);
  - the a₂₁ term of the harmonic part, −Z(5π−14)a₂₁/(90π)(Y₄₀+4Y₄₂), equals c₂R₂(q1·q2) exactly: the one
    piece of the ψ₄₁ constants that R₂ alone predicts;
  - the E term Z(3π−8)E/(540π)(Y₄₀+4Y₄₂) reproduced exactly, but from the ordinary recursion (E-linear part of
    ψ₃₀ and Π₄ψ₂₀), not from R₂;
  - the pure-Z constants: solvability ⟨Y₄ₗ, 12ψ₄₁ + 2ψ₄₂ − 2Vψ₃₀ + 2Eψ₂₀⟩ = 0 holds to 1e-11 with the repo
    constants at two new parameter points; with only the R₂ (a₂₁) term it fails by 0.02–0.4.
* What N does give that the repo's recursion code does not have explicitly:
  1. **Leading and sub-leading logs in closed form at first-order cost**, for all p:
     ψ_{2p,p} = R₂ᵖ1/p! and ψ_{2p+1,p} = Φ¹(R₂ᵖ1)/p! (ring functions). E.g. ψ₅₂ = Φ¹(ψ₄₂)
     (`out_a8_subleading.txt`), ψ₆₃, ψ₈₄. These are new closed forms relative to `src/`, but they are the
     easy end of the recursion.
  2. **Bookkeeping of conventions**: a change of length unit ln ρ → ln(ρ/ρ₀) acts as e^{−ln ρ₀ N}; it tells
     exactly how a₂₁, a₄₀, a₄₂ shift between papers' conventions (a₂₁ shifts by ln ρ₀ × coefficient of ψ₂₁, etc.).
  3. **A gauge-independent obstruction** usable in proofs (Proposition 2): R₂, and more generally the
     spectral-sequence data of (𝒮_H, filtration, N). This is conceptual, not numerical.
  4. A structural check for any Fock code: (ψ_{k,1} + 2ψ_{k,2} ln ρ + …) must itself be a solution with seed R₂h.
* What it does not give: any constant not already requiring the same integrals; no S → P° information; no
  statement about the physical eigenfunction (N of an L² eigenfunction is a formal local solution, nothing more).

## 3. Priority 1 in detail

**(a) Class and commutation.** Precise setting in which the claim is exact: formal sums
Σ_{k ≥ 0} Σ_{p ≤ P(k)} ρ^k ℓ^p ψ_kp with ℓ a formal variable and ψ_kp ∈ H²(S⁵); θ := k + ∂_ℓ,
H := −½ρ⁻²(Δ_S + θ(θ+4)) + ρ⁻¹v − E (values with L² coefficients), N := ∂_ℓ. H contains no ℓ, so [H, N] = 0
identically; (Nψ)_{k,p} = (p+1)ψ_{k,p+1}, so Nψ has coefficients in the same space and satisfies the same
distributional equations: N𝒮_H ⊂ 𝒮_H, and Nψ of a regular solution is regular. "Polyhomogeneous" here is purely
formal (no convergence, no asymptotic meaning); the angular coefficients are functions on S⁵, so single-valuedness
in the angles is not an issue; the only multivaluedness is in ρ. Regularity at the binary collisions is encoded as
"H² coefficients + distributional equation" — adequate (1/r-type solutions have δ sources) once vψ ∈ L² is
justified for H² rather than bounded ψ (F3). Leading-term lemma (lowest degree is a log-free harmonic polynomial)
re-derived: correct, so 𝒮_H ≅ ∏𝓗_n as filtered spaces.

**(b) Gauge.** Φ ↦ Φ(1+K) conjugates N_𝓗 ↦ (1+K)⁻¹N_𝓗(1+K). Gauge independent:
(i) N itself on 𝒮_H and the filtration; (ii) the graded part gr²N = R₂: 𝓗_n → 𝓗_{n+2};
(iii) the conjugacy class of N_𝓗 under the unipotent group {1+K} (hence Jordan type, leading logs R₂ᵖh/p!);
(iv) secondary data in the usual sense: N₄ restricted to ker R₂, modulo im R₂ (parity gauges: N₄ ↦ N₄ + [R₂, K₂]).
Not gauge independent: every individual component beyond R₂. In particular N₄1 can be gauged to anything
(K₂R₂1 is arbitrary in 𝓗₄ because R₂1 ≠ 0); in the repo's gauge (a₂₁ convention of `psi20`, Y₄-free `psi40`) it is
N₄1 = l0(Z)Y₄₀ + l2(Z)Y₄₂ + Z(3π−8)E/(540π)(Y₄₀+4Y₄₂). The README is consistent with this but silent on it (F4).

**(c)** see §2. Re-derivation: Nᵖ(Φh) = Φ(N_𝓗ᵖh), compare coefficients of ℓ^{p−1}. In recursion terms: level-p
equation at degree k is (Δ_S + k(k+4))ψ_{k,p} + (2k+4)(p+1)ψ_{k,p+1} + (p+1)(p+2)ψ_{k,p+2} = 2vψ_{k−1,p} − 2Eψ_{k−2,p};
the substitution φ_{k,p} = (p+1)ψ_{k,p+1} maps solutions to solutions.

**(d)** `a2_R2.py`: Laplacians re-derived and tested against the Cartesian Δ₆; S⁵ integrals by closed-form
μ-integration and Fourier integration (README: Legendre expansion); spot-checked by quadrature. All five seeds, all
pairs: identical to `out_dressing.txt`; only Z₁λ, Z₂λ non-zero. Control that must fail: two centres −1/|q_a|,
−1/|q_b| at angle χ; the pair residue on seed 1 vanishes at χ = 0, π/2 and is non-zero at π/6, π/3; at 3π/4
it reproduces helium's ((2−π)/(3π), (π−2)/(6π)) after the factor −1/√2. N = 0 for λ = 0: `a7_controls.py` verifies
(Φ₁⊗Φ₂)Φ_E on seeds 1 and q1·q2 through degree 6 against the ℝ⁶ equation, no logs.

**(e)** Theorem for all p and all seeds: ψ_{n+2p,p}[h] = R₂ᵖh/p! (N_𝓗ᵖh has lowest degree n+2p with degree-(n+2p)
part R₂ᵖh; every other term of N_𝓗 raises degree further). ψ₄₂ recomputed = Z²(π−2)(5π−14)/(180π²)(ρ⁴ − 8|q1×q2|²),
equal to the repo's `psi42`; control 5π−13 fails. The Liverts–Barnea paper itself was not consulted (nor by the
README: it quotes `codex_literature.md`). ψ₆₃, ψ₈₄ identical to `out_leading_logs.txt` (`a5_leading.py`).

**(f)** `a6_prop2.py`, from the audit's own tables. d = −1: det = −(α²+4β²) ✓. d = 0: stabilizer of R₂1 in so(6)
has dimension 6 at three couplings ✓; nilpotency argument ✓ (holds for complex Y); the 𝓗₁ commutator equals the
README formula, and its q2-coefficient (π+4)Z₁² + (3π−4)Z₂² is positive definite, which is the reason it is
non-zero for all real charges (README just writes "≠ 0"). d = 1: 110 non-zero 2×2 minors, gcd 1; a witness pair
has non-zero resultant (a polynomial in π) and is non-zero on the axis; covariance reduction to two columns is
correct (the kernel is an so(3)-submodule of ℂ²⊗ℂ³). Codex's certificate is confirmed. Equivariance of Φ is used
exactly once, to subtract X₀ ∈ so(3) before the d = 1 step; see F2.

## 4. Findings

**F1 (weight; Verdict item 2 and item 4, §4 "Log ladder").** The first place where N_𝓗 beyond R₂ matters is ψ₄₁,
and the README stops before it. The checks it lists (ψ₃₁, ψ₄₂, ψ₆₃, ψ₈₄) test R₂ and Φ¹ only. Nowhere is it said
that the next component N₄1 is the harmonic part of ψ₄₁ already in the repo (phase 14), that it carries ln 2,
Catalan and ζ(3) while R₂ has only ℚ + ℚ/π, and that N offers no route to it other than the ψ₄₀ solvability.
*Fix:* add two sentences to the ladder bullet: "N_𝓗1 = R₂1 + N₄1 + …; in the gauge of `src/` N₄1 is
`psi41_harmonic` at a₂₁ = 0 (verified: `audit/`). Each component of N_𝓗 costs the corresponding log-free
solvability projection; the ladder saves nothing." and weaken "the one substantive object" accordingly.

**F2 (statement-changing, Verdict item 3).** "No dressed generator outside so(3) commutes with N, for any choice
of Φ" contradicts the hypothesis of Proposition 2 (so(3)-equivariant Φ). Counterexample to the literal statement:
Φ′ = Φ e^{cK_μ} (K_μ raises degree, so e^{cK_μ} is a legitimate 1+K, not equivariant); X := e^{−cK_μ}L_i e^{cK_μ}
= L_i − c[K_μ, L_i] ∈ 𝔤 (exact, [K, K] = 0; e.g. L₁ − cK_{(q1,3)} for μ = (q1, 2), `a6_prop2.py`), X ∉ so(3), and
X_{Φ′} = ΦL_iΦ⁻¹ = L_i commutes with N. In the operator reading ("X_Φ is not a rotation") the claim is not refuted
but not proved either for non-equivariant Φ: the degree-3 condition becomes [X₁ + [K₁, X₀], R₂] = 0, not covered by
the rank computation. *Fix:* "for any so(3)-equivariant Φ" in the Verdict and in "Verdict on question 3".

**F3 (proof gap, small; §1 "Class").** The recursion needs vψ ∈ L²(S⁵) for ψ ∈ H²(S⁵); the README states it for
bounded f and then notes H² does not give boundedness. *Fix:* Hardy's inequality in the three transverse
dimensions (‖ψ/r‖₂ ≤ 2‖∇ψ‖₂), or Sobolev H² ⊂ L¹⁰ with v ∈ L^{3−ε}. Also say what the coefficient space of 𝒫 is
(H² suffices) so that "[H, N] = 0 on 𝒫" is a statement about defined operators.

**F4 (wording, §4).** State what is gauge independent: N, R₂ = gr²N, the conjugacy class of N_𝓗; and that N₄1 is
pure gauge-plus-convention (it can be conjugated to any element of 𝓗₄). As written a reader may take
"N_𝓗 = R₂ + …" as a canonical expansion.

**F5 (wording, Verdict item 4 and §7 row "NᵖΦ(1) ≠ 0").** "ψ_{2p,p} = R₂ᵖ1/p!, exact here for p ≤ 4" mixes two
things: the identity is a theorem for all p (and all seeds); the *evaluation* and the non-vanishing are for p ≤ 4.
Also the §7 row "ψ₈₄ one code" can be updated: recomputed here with an independent integrator, identical.

**F6 (wording, Verdict paragraph on Thread B).** "allowing elliptic integrals lifts Theorem 2" is stated as a
result; §6 says "(formal)", defines no symbol class and §7 says "argued". With branch-dependent functions on phase
space admitted, the lift is close to the flow-box tautology of §0. "at third order the orbit curve has genus 5"
needs "for Z₁Z₂λ ≠ 0, generic orbits" (genus 1 if one charge vanishes, as §6 says). *Fix:* "elliptic integrals
are what a lift of Theorem 2 would require (argued, not constructed)"; add the hypothesis.

**F7 (wording, §7 row "logs lift B1").** "formula checked symbolically": `tower.py` evaluates at one rational
point with three F's. The proof (Jacobi) does not need it. The log coefficient (Z₁/4){F, a}/a^{3/2} is relative to
the normalization log[(B+√a r)/(B−√a r)] (∼ 2 ln t), consistent with the residue (Z/2){F, a}/a^{3/2} of [SP].

**F8 (wording, Verdict item 2).** "a canonical operator that the earlier studies did not see" / "the one
substantive object": N is the nilpotent part of the monodromy of a regular-singular problem (the README says so
later, "no novelty is claimed"). The Verdict should carry that qualifier, given F1.

**F9 (note, §4 Proposition 2, d = 0).** Add the reason the 𝓗₁ commutator is non-zero for all real (Z₁, Z₂) ≠ 0:
positive definiteness of (π+4)Z₁² + (3π−4)Z₂².

**F10 (note, §6 hydrogen orbit).** The test orbit has k² = p² − 2Z/r ≈ 0.05 (near threshold), which is why
|p(t) − p∞| at t = 50, 400 does not yet show the 1/t law. The Taylor-coefficient check at Z = 0 is unaffected.

No error was found in: Φ_s recursion, FP argument, pole bound, R(s) residues, Φ_E = ₀F₁(; Λ+3; −Eρ²/2),
first-order closed forms, χ examples of §3, θ_Φ formula, the "unit" statement, the transmutation recursion.

## 5. Re-derived / recomputed versus only read

| item | how |
|---|---|
| lapS, lapP | re-derived (chain rule), tested against Cartesian Δ₆ (`a1_tests.py`) |
| S⁵ integration | own exact integrator, different method; tested against mpmath quadrature |
| R₂ on 1, q1·q2, r1²−r2², q1, q2, all pairs | recomputed exactly; identical (`out_a2_R2.txt`) |
| angle control | new (quadrature) |
| ψ₂₁, ψ₃₁, ψ₄₂ vs `src/` | recomputed exactly (`out_a3_ladder.txt`) |
| ψ₄₁: equation (all Z-orders), a₂₁ term, E term | recomputed (exact; Z² part numerically 1e-15) |
| ψ₄₁ pure-Z constants (ln 2, G, ζ(3)) | **not recomputed**; solvability verified numerically (1e-11) with the repo's ψ₃₀, ψ₂₀ at new parameters |
| ψ₆₃, ψ₈₄ | recomputed exactly; identical (`out_a5_leading.txt`) |
| Proposition 2, all three steps, gcd certificate | recomputed (`out_a6_prop2.txt`) |
| hydrogen ₁F₁, ladders (symbolic l, to r¹⁰), Runge–Lenz identity (symbolic l, generic solution) | recomputed / proved (`out_a7_controls.txt`) |
| two-nucleus transmutation | recursion re-derived; verified through degree 6 on two seeds |
| Mellin "unit", H⁻¹S₀H, θ_Φ, FP existence, pole bound, leading-term lemma, gauge action | re-derived by hand |
| genus 5, quotient decomposition | recounted by hand |
| B1 log lift | proof read and checked (Jacobi); `tower.py` output read |
| hydrogen p∞ / Dyson series | read only |
| §3 (ii) conditional non-differentiability, [SFA] theorems, scattering citations | read only |
| Liverts–Barnea paper, Morgan, FHOS | not consulted |
| Codex scripts | read `review2_checks.py`; its results reproduced independently, not rerun |

## 6. Files

`aud_core.py` (calculus), `a1_tests.py`, `a2_R2.py`, `a3_ladder.py`, `a4_psi41.jl` (+ generated `a4_rhs_Z2.jl`,
`a3_rhs_Z2.txt`, `a2_store.pkl`), `a5_leading.py`, `a6_prop2.py`, `a7_controls.py`, `a8_subleading.py`; outputs
`out_a*.txt`. Order: a1, a2, a3 (run in this folder), then from the repo root
`julia --project=. derivations/symmetry_dressing/audit/a4_psi41.jl`, then a5–a8.
