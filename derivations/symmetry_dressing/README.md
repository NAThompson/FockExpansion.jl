# Beyond algebraic symbols: dressing at the triple collision, and the monodromy

    H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E   on ℝ⁶ ∋ (q1, q2),   V = v(ω)/ρ,   ρ² = r1² + r2²,   θ = q·∂

**Verdict.** The dressing Φ (free harmonic solutions ↦ Fock solutions) exists, and Φ S₀ Φ⁻¹ carries the whole
conformal algebra of Δ₆ to the helium Fock solutions, ∂/∂q1 included (S → P°). For helium this is bookkeeping,
and the reason can be stated exactly:

1. In the degree-completed Mellin calculus (meromorphic functions of θ, angular operators, homogeneous multipliers)
   H is a *unit* for generic θ: Φ_s = H⁻¹(−½Δ), and H⁻¹S₀H = S₀ + H⁻¹[S₀, V] for S₀ commuting with Δ. The left ideal
   of H is everything and the quotient "symmetries modulo H" is zero: the calculus classifies nothing. This is the
   disease "1/(T − E) is a symbol" of `../symmetry_pseudo`, with the indicial roots in place of the shell. The
   generic-θ inverse does not act on ker H; what acts there is the finite part at the indicial roots θ = n, and all
   content is in that polar data, i.e. in the solution space itself.
2. The solution space carries the standard nilpotent monodromy of a regular-singular problem, the **monodromy
   logarithm N = ∂/∂(ln ρ)**. It is the Fock recursion relabelled, not a new tool: H written in (ρ, ln ρ) has no
   explicit ln ρ, so ∂/∂ln ρ commutes with it. It is outside the operator classes of the earlier studies (θ = degree + N; e^{2πiθ} = e^{2πiN} is the loop ρ → e^{2πi}ρ on the complexified
   radial cover at fixed angles, an exact non-differential symmetry of H on formal polyhomogeneous series; it is
   the identity on single-valued functions and not a new observable on L²). N = 0 for hydrogen, for two nuclei (λ = 0) and for free motion; N ≠ 0 for helium,
   with leading part R₂ ∝ Z₁λ, Z₂λ only (R₂1 = Fock's coefficient). N preserves L and parity: it maps S to S.
3. **No dressed generator outside so(3) commutes with N, for any so(3)-equivariant Φ** (translations, so(6), dilation,
   special conformal; λ ≠ 0, (Z₁, Z₂) ≠ 0 real; §4). So none of them is a log-free graded operator: each must carry
   ln ρ explicitly. That is what is proved; that none is differential on sectors is conditional (§3), and a
   finite formula in the couplings with non-local angular coefficients is not excluded. In the controls they are
   simpler: for hydrogen Φ∇Φ⁻¹ = (lowering part of the Runge–Lenz vector) × Λ⁻¹, first order in Z, a first-order
   radial ladder on each l.
4. Dressed ∂/∂q1 applied to an S-wave Fock solution Φh is Φ(∂h): it uses only the free constants h of the S state
   and the complete P° recursion: the construction supplies no shortcut from S-state angular functions to P-state ones. What *is* obtained
   from the structure is a statement inside one sector: the log terms of a Fock solution are the log-free terms of
   other Fock solutions, ψ_{k,p}[h] = ψ_{k,p−1}[N_𝓗 h]/p (the standard decoupling of the recursion, written as an
   operator; it saves nothing, each component of N_𝓗 costs the same solvability projection as in the recursion).
   What N does give is listed in §4: the theorem ψ_{2p,p} = R₂ᵖ1/p!, ψ_{2p+1,p} = Φ¹(R₂ᵖ1)/p! for all p (evaluated
   and non-zero here for p ≤ 4), the convention shift ln ρ → ln(ρ/ρ₀), the gauge-independent obstruction R₂, and a
   consistency check for Fock codes.

Thread B (§6): in the p-space calculus of `../symmetry_pseudo`, allowing logarithms lifts B1 (every free invariant
F(p, M) extends at first order, s¹ = {F, W}; proved); elliptic integrals are what a lift of Theorem 2 would require
(argued, not constructed: no symbol class is defined, and with branch-dependent functions admitted the lift is close
to the flow-box tautology of §0); at third order, for Z₁Z₂λ ≠ 0 and generic orbits, the orbit curve has genus 5 and
the integrals are iterated. The resulting series is the Dyson expansion of F ∘ (wave map) from
t = ±∞; for hydrogen this is checked against the algebraic p∞ through second order.

Nothing in the earlier studies is contradicted. One addition: the differential/algebraic theorems say "only
functions of L"; e^{2πiθ} is a function of θ that commutes with H exactly and is not a function of L. It is the
identity on single-valued functions and is invisible to symbols; it acts non-trivially only on logarithmically
multivalued germs (an enlarged domain as well as an enlarged operator class).

![resonances by coupling pair and leading logs](symmetry_dressing.png)

Nothing here is machine-checked. Exact computations are sympy (rationals and π); Codex computed the first two
orders independently (`codex/INDEPENDENT_1.md`; exact agreement, `out_compare_codex.txt`) and reviewed this text
(`codex/REVIEW_2.md`, `COLLAB.md`). An independent audit recomputed §§1–4 with its own code (`audit/AUDIT.md`); its
findings F1–F10 are applied.

## 0. The two trivial extremes

* **Local analytic.** Near a point with r1 r2 r12 ≠ 0, H is elliptic with analytic coefficients; solutions are
  parametrized by analytic Cauchy data on a non-characteristic analytic hypersurface (Cauchy–Kovalevskaya), and
  any linear map of admissible Cauchy data is a "symmetry" (an endomorphism of solution germs, not an operator of
  a calculus). In the symbol calculus this is the flow box of `../symmetry_pseudo` §1. Everything extends.
* **Global.** If A commutes with H on L² and Hψ = E₀ψ, then Aψ lies in the E₀-eigenspace. An S eigenfunction can be
  mapped to a P eigenfunction only if E₀ is degenerate between the sectors (hydrogen: Runge–Lenz; control). On the
  continuum, for each channel a, Ω_a^±A₀Ω_a^±* (modified channel wave operators) commutes with H for every bounded A₀
  commuting with the channel Hamiltonian H_a (our deduction from the intertwining property, §6).

## 1. Setting

* **Grading** by homogeneity in q: Δ has degree −2, V degree −1, E degree 0. Polyhomogeneous series
  𝒫 = {Σ_k Σ_p ρ^k (ln ρ)^p ψ_kp(ω)}, k ∈ ℤ bounded below, finitely many p for each k, ω ∈ S⁵, ψ_kp ∈ H²(S⁵),
  ln ρ a formal variable (purely formal series: no convergence or asymptotic meaning).
  Δ(ρ^s f) = ρ^{s−2}(Δ_S + s(s + 4))f; on spherical harmonics of degree k this is (s − k)(s + k + 4):
  Δ = ρ⁻²(θ − Λ)(θ + Λ + 4), Λ := −2 + (4 − Δ_S)^{1/2}.
* **Class.** 𝒮_H := {ψ ∈ 𝒫 : Hψ = 0 in the sense of distributions on S⁵ for each coefficient, ψ_kp ∈ H²(S⁵),
  k ≥ 0}. vψ ∈ L²(S⁵) for ψ ∈ H²(S⁵) (Hardy's inequality in the three transverse dimensions, ‖ψ/r‖₂ ≤ 2‖∇ψ‖₂), so
  H is defined on 𝒫 with L² coefficients and the equations
  (Δ_S + k(k + 4))ψ_kp = … make sense in L² with the self-adjoint Δ_S; the 1/r-type local solutions at r1, r2,
  r12 = 0 are not distributional solutions (they produce δ sources) and the ρ^{−k−4} solutions are excluded by k ≥ 0.
  This is the regular formal class (the Friedrichs branch at the binary collisions); H²(S⁵) alone does not give
  boundedness, which for actual weak solutions is Kato's theorem, and convergence of a formal series is a separate
  matter. (Recalled, not used: near a two-body
  coalescence such solutions are analytic in (q, r); Fournais–Hoffmann-Ostenhof–Hoffmann-Ostenhof–Sørensen 2009.
  Morgan, Theor. Chim. Acta 69 (1986) 181: the S-state Fock expansion converges pointwise.) The Fock solutions of the
  repo live in 𝒮_H; the bare ∂/∂q1 does not preserve the class (∂ψ jumps like −Z₁ q̂1 ψ at r1 = 0, and
  H∂ψ = −(∂V)ψ).
* **E is perturbative** (degree 0 against −2), and never resonant by itself: Δ(ρ²h) = (4n + 12)h. Dressing by E
  alone is Φ_E h = ₀F₁(; Λ + 3; −Eρ²/2) h. Taking (−½Δ − E) as the free operator instead changes nothing
  (Φ = Φ_{V|E} ∘ Φ_E) except that only the Euclidean algebra commutes with it; with Δ the whole conformal algebra is
  available, so Δ is the free operator here.
* 𝓗_n := harmonic polynomials of degree n on ℝ⁶, 𝓗 := ∏_n 𝓗_n. The leading term (lowest k, highest p) of any
  ψ ∈ 𝒮_H is a harmonic polynomial: 𝒮_H is filtered by leading degree with gr 𝒮_H = ⊕ 𝓗_n.

## 2. The dressing (question 1)

**Proposition 1.** (a) *Existence.* Φ := FP_{s=n} Φ_s on 𝓗_n, where for generic s

    Φ_s(ρ^s f) = Σ_j ρ^{s+j} M_j(s) f,   M_0 = 1,   M_j(s) = 2 R(s + j)[v M_{j−1}(s) − E M_{j−2}(s)],
    R(s) := (Δ_S + s(s + 4))⁻¹   (simple poles at s = k and s = −k − 4, residue ∝ projector on degree k),

satisfies H Φ_s(ρ^s f) = −½Δ(ρ^s f) for all f (not only harmonic ones): Φ_s = H⁻¹ ∘ (−½Δ), the Neumann series
(1 − 2Δ⁻¹(V − E))⁻¹. For f = Y ∈ 𝓗_n the right side is −½(s − n)(s + n + 4)ρ^{s−2}Y, holomorphic and zero at
s = n, and H does not depend on s, so the finite part at s = n is a solution: Φ: 𝓗 → 𝒮_H, Φh = h + higher degree,
so(3)-, parity- and (Z₁ = Z₂) exchange-equivariant, an isomorphism of filtered spaces.
(b) *Poles and logs.* FP_{s=n}[(s − n)^{−p} ρ^s] = ρⁿ lnᵖρ/p!: the coefficient of lnᵖρ is the Laurent coefficient
of order −p. v and E are even under q → −q, so M_j(s)Y has the parity of Y and a factor R(s + i) is resonant at
s = n only for even i: the pole order of M_j at s = n on 𝓗_n is ≤ ⌊j/2⌋. Hence ψ_kp = 0 for p > (k − n)/2, the
first log is ρ^{n+2} ln ρ, and its coefficient is the residue

    R₂ h := Π_{n+2}[2 v Φ¹h] / (2n + 8)  ∈ 𝓗_{n+2},     Φ¹h = 2Δ⁻¹(Vh)

(E drops out: ρ²h ⟂ 𝓗_{n+2}).
(c) *Freedom.* Any other dressing is Φ(1 + K), K: 𝓗 → 𝓗 any filtration-raising map (equivariant, parity- or
exchange-preserving if Φ is to be); every such K occurs. R₂ does not depend on the choice. The finite part depends
on the unit of length: replacing ln ρ by ln(ρ/ρ₀) (prefactors and couplings untouched) replaces Φ by
e^{−ln ρ₀ N}Φ = Φ e^{−ln ρ₀ N_𝓗} (§4). There is no canonical Φ; a scale-covariant one needs ln(Zρ) or ln(λρ), and
is still not unique.
(d) *Class.* Φ lies in the degree-completed algebra generated by ρ, multiplication by v(ω), functions of θ and Λ with poles on the
indicial lattice, and (through the finite parts) ln ρ. Beyond first order it is a word in the non-commuting v
and Λ, not visibly a function of θ times fixed angular operators (no non-existence statement is made). First order is closed form and hydrogenic, pair by pair
(u = radical × polynomial): e.g.

    Φ¹1 = −Z₁r1 − Z₂r2 + λr12/2,    Φ¹(q2) = −(Z₁r1 + Z₂r2/2) q2 + λ r12 (q1 + 3q2)/8,
    Φ¹(q1·q2) = −(Z₁r1 + Z₂r2)(q1·q2)/2 + λ r12 (6ρ² − 5r12²)/24.

*Second order, exactly* (`dressing.py` → `out_dressing.txt`; seeds 1, q1·q2, r1² − r2² (S), q1, q2 (P°)):

| coupling pair | Φ² in ℚ[q][r1, r2, r12]? | R₂ |
|---|---|---|
| Z₁², Z₂², λ², Z₁Z₂, E | yes (closed forms in the output) | 0 |
| Z₁λ, Z₂λ | no (ansatz radical × radical × polynomial inconsistent; in general, Codex: the log-free equation contains R₂h/ρ², and no Laplacian of the ring has the divisor ρ² = 0) | ≠ 0, in ℚ + ℚ/π |

    R₂1 = −λ(π − 2)/(3π) · [(Z₁ + Z₂) q1·q2 − ½(Z₁ − Z₂)(r1² − r2²)]        (Z₁ = Z₂: Fock's −Z(π−2)/(3π) (r1·r2) ln ρ²)

R₂q1, R₂q2 ∈ 𝓗₃^{P°} (dimension 4) and R₂ on 𝓗₂^S are in the output; all agree exactly with Codex's independent
tables. The log-free Zλ parts of Φ² are not in the ring; they are defined by the resolvent series
Σ_{k≠n+2} Π_k[source]/((n + 2 − k)(n + k + 6)) (H²-convergent; one particular solution, not necessarily the
finite-part gauge), and no closed form was sought. The ring solutions in the output are likewise particular
solutions, defined up to harmonic polynomials.

**Controls.** *Hydrogen* (ℝ³; `hydrogen.py`): Φ = e^{−κr} ₁F₁(Λ + 1 − Z/κ; 2Λ + 2; 2κr), κ² = −2E, a confluent
hypergeometric function of the operator Λ; Φ¹ = −Z r (Λ + 1)⁻¹; the coefficients c_j(l) have poles only at negative
l: no resonance, no log, and so(3)-equivariance leaves no freedom (Hom_{so(3)}(𝓗_l, 𝓗_{l+j}) = 0). The irregular
solutions (excluded class) do resonate: the logarithm of the irregular Coulomb function.
*Two nuclei* (λ = 0): let Φ_a be the transmutation (Δ_a + 2Z_a/r_a)Φ_a = Φ_aΔ_a on all polynomials in q_a
(Φ_a(r^{l+2m}Y_l) = Σ_j c_j^{(m)} r^{l+2m+j} Y_l, with the recursion
(2m + j)(2m + j + 2l + 1)c_j^{(m)} + 2Z c_{j−1}^{(m)} = 2m(2m + 2l + 1)c_j^{(m−1)}, always solvable). Then
Φ = (Φ₁ ⊗ Φ₂) ∘ Φ_E is a log-free dressing to all orders. The same argument in Jacobi coordinates covers λ alone.
So R₂ = λ(Z₁R^{(1)} + Z₂R^{(2)}) for every n (proved), as the table shows for the five seeds.
*Free:* Φ_E above.

## 3. Dressed symmetries (question 2)

For S₀ in the conformal algebra 𝔤 of Δ₆ (translations ∂; so(6); dilation θ; special conformal
K_μ = 2x_μθ − ρ²∂_μ + 4x_μ; all preserve 𝓗) put S_Φ := Φ S₀ Φ⁻¹ on 𝒮_H.

* **Tautology, stated.** Φ is an isomorphism 𝓗 → 𝒮_H, so *every* linear map of 𝓗 becomes a "symmetry";
  S₀ ↦ S_Φ is a representation of 𝔤 because conjugation preserves commutators (2d: the algebra closes, and that
  says nothing). In the generic-s calculus S_Φ = H⁻¹S₀H = S₀ + H⁻¹[S₀, V] for S₀ commuting with Δ, and
  θ_Φ = θ + H⁻¹(V − 2E). Concretely, for ψ ∈ 𝒮_H,

      ∂_Φψ = ∂ψ + χ,   Hχ = (∂V)ψ,   χ := ∂_Φψ − ∂ψ

  (χ is fixed by Φ, not by regularity alone: regular solutions of H can be added. Seed 1: ∂_Φ Φ(1) = 0, so
  χ = −∂Φ(1) = Z₁ q̂1 − λ(q1 − q2)/(2r12) + …, which cancels the jump of ∂ψ at r1 = 0 and r12 = 0. Seed q1·q2,
  Z₁ part: χ¹ = Z₁ q1×(q1×q2)/(2r1).) The generic-s identity is not a formula on resonant solutions: finite parts
  are not multiplicative. So (2b): S_Φ preserves the class 𝒮_H by construction, and the bare generator does not.
* **Hydrogen: the dressed generators are the hidden symmetry** (`hydrogen.py`, exact). On Φ(𝓗_l) at energy E:

      ∇_Φ ψ_l = Π₋(∇ − (Z/l) x̂)ψ_l   (l ≥ 1; zero on l = 0),
      K_Φ ψ_l = ((2l + 1)/γ_l) Π₊(−∇ − (Z/(l + 1)) x̂)ψ_l   (γ_l ≠ 0),   γ_l = (2E(l+1)² + Z²)/((2l+3)(l+1)²),
      A ψ_l = [½(p×L − L×p) − Z x̂]ψ_l = l ∇_Φψ_l + (γ_l(l + 1)/(2l + 1)) K_Φψ_l,   i.e.  A = ∇_Φ Λ + K_Φ f(Λ)

  (l is the *input* degree, Λ acts first; Π∓: the l ∓ 1 component, an angular projector; radial form: the
  factorization ladders (d/dr + (l+1)/r − Z/l)F_l = (2l+1)F_{l−1}, (−d/dr + l/r − Z/(l+1))F_l = γ_l F_{l+1}). So ∇_Φ
  is first order in Z, E-independent, a first-order radial ladder on each l, and the lowering component of the
  global symmetry A divided by l. K_Φ exists also at γ_l = 0, where it cannot be rebuilt from A. Φ itself is an
  infinite series. For two nuclei the one-centre lowering map commutes with H₁ + H₂; that it equals (∂_{q1})_Φ for
  the particular Φ = (Φ₁ ⊗ Φ₂)Φ_E is argued, not computed (other equivariant gauges give other dressed ∂).
* **Helium: (2a) nothing simpler was found, and one kind of simplicity is excluded.** (i) Proved (Proposition 2):
  outside so(3) no S_Φ commutes with the monodromy, so none is a log-free graded operator (Codex's formulation,
  `codex/INDEPENDENT_1.md` §5). This does not determine the full log structure of S_Φ. (ii) Conditional: a
  non-rotational S_Φ is not, on a non-zero block between fixed-(L, parity) sectors, a finite-order differential
  operator with coefficients analytic or polynomial in ln ρ over 𝔽₆ — by `../symmetry_full_analytic` Theorems 2′
  and A′, *if* (a) the Fock solutions are dense in the local solutions (jets at a point) and (b) the formal action
  is realized on convergent germs. Neither is proved: Morgan's convergence theorem is for S eigenfunctions, and a
  Runge (Lax–Malgrange) theorem on a ball containing the Coulomb collisions is not a standard citation. (iii) Not
  settled: a formula of finite order in the couplings with non-local angular coefficients. The generic-s closed
  form S₀ + H⁻¹[S₀, V] contains H⁻¹, which proves nothing either way.
* **(2c) The image of the S-wave solution** (`obstruction.py` A). Let ψ_S = Φh, h = 1 + c₂ q1·q2 +
  c₂′(r1² − r2²) + h₄ + … (c₂′ = 0 for a singlet with Z₁ = Z₂; c₂ is the first free Fock constant, in the gauge
  Φ). Then (∂_{q1})_Φψ_S = Φ(c₂ q2 + 2c₂′ q1 + ∂h₄ + …):

      degree 1:  c₂ q2 + 2c₂′ q1
      degree 2:  Φ¹ of it:  c₂[−(Z₁r1 + Z₂r2/2) q2 + λ r12 (q1 + 3q2)/8] + 2c₂′[−(Z₁r1/2 + Z₂r2) q1 + λ r12 (3q1 + q2)/8]
      degree 3:  ρ³ ln ρ · (c₂ R₂q2 + 2c₂′ R₂q1)/ρ³  +  log-free part  +  ∂h₄

  with, for c₂′ = 0 (ψ = q1 f + q2 g; `out_obstruction.txt` has the general case),

      R₂q2:  f = −λ[Z₁(πr1² + (16 − 7π)r12² + (9π − 24)r2²) + Z₂((9π − 24)r1² + (16 − 5π)r12² − 3πr2²)]/(60π)
             g =  λ[Z₁((3π − 8)r1² + (6π − 14)r12² + (24 − 10π)r2²) + Z₂(−πr1² + (π − 2)r12²)]/(30π).

  The P° equation: exact at degrees −1 and 0 (source orders); at degree 1 exact for the pairs Z₁², Z₁Z₂, Z₂², λ², E
  (closed forms), and for Z₁λ, Z₂λ the solvability condition (source − 10·log coefficient ⟂ 𝓗₃^{P°}) holds exactly
  and by independent 2D quadrature (10⁻¹⁹; without the log term the projections are 10⁻³…10⁻²). The log-free Zλ
  part of degree 3 was not evaluated pointwise, by either collaborator. How much is tautological: Φ(∂h) solves the
  equation by definition; what the computation checks is signs, normalizations and the two independent residue
  codes. Note what entered: c₂ and the P° dressing. Nothing else of ψ_S.

## 4. The monodromy and the obstruction (questions 2d, 3)

On 𝒫 put N(ρ^k lnᵖρ ψ) := p ρ^k ln^{p−1}ρ ψ. Then θ = 𝔡 + N (𝔡 = multiplication by the degree k; the Jordan
decomposition of θ), N commutes with ρ^{±1}, with angular operators and with θ, so **[H, N] = 0 exactly** and
N: 𝒮_H → 𝒮_H; e^{2πiN} = e^{2πiθ} on integer degrees is the continuation ρ → e^{2πi}ρ. N is canonical (no choice of
Φ; so are functions of N), commutes with L and parity, is nilpotent on each finite-degree truncation
(topologically nilpotent on 𝒮_H), and

    N_𝓗 := Φ⁻¹NΦ = R₂ + (terms raising the degree by ≥ 3; ≥ 4 if Φ respects parity),      e^{−τN}Φ = Φ e^{−τ N_𝓗}.

* **What is gauge independent.** N on 𝒮_H and the filtration; R₂ = gr²N; the conjugacy class of N_𝓗 under
  {1 + K} (hence its Jordan type and the leading logs). Every individual component beyond R₂ is gauge and
  convention: N_𝓗 ↦ (1 + K)⁻¹N_𝓗(1 + K), and N₄1 can be conjugated to any element of 𝓗₄ because R₂1 ≠ 0. The
  expansion above is not canonical.
* **N is the recursion.** The level-p equation at degree k,
  (Δ_S + k(k+4))ψ_{k,p} + (2k+4)(p+1)ψ_{k,p+1} + (p+1)(p+2)ψ_{k,p+2} = 2vψ_{k−1,p} − 2Eψ_{k−2,p}, is mapped to itself
  by φ_{k,p} = (p+1)ψ_{k,p+1}. Each component of N_𝓗 is a solvability projection that the recursion computes
  anyway, at the same cost. R₂ needs ring integrals (values in ℚ + ℚ/π). The next component is already in the
  repo: in the gauge of `src/`, N₄1 is exactly the harmonic part of ψ₄₁ — the phase-14 constants
  `psi41_harmonic_coefficients` (π, ln 2, Catalan, ζ(3)) plus the E term Z(3π − 8)E/(540π)(Y₄₀ + 4Y₄₂) — and it
  needs the k = 4 solvability of the log-free level (ψ₃₀, ψ₂₀). N gives no route to it and nothing here computes
  it; the audit verified the identification (`audit/AUDIT.md` §2: the repo's ψ₄₁ satisfies the ladder equation, and
  its a₂₁ term is c₂R₂(q1·q2), the one piece R₂ alone predicts).

* **Log ladder.** ψ = Σ_p (lnᵖρ/p!) [Nᵖψ]_{log-free}, and Nᵖ(Φh) = Φ(N_𝓗ᵖh): ψ_{k,p}[h] = ψ_{k,p−1}[N_𝓗h]/p.

  **Theorem (leading and sub-leading logs, all p, all seeds).** For h ∈ 𝓗_n: ψ_{n+2p,p}[h] = R₂ᵖh/p!, in every
  gauge; and for Φ respecting parity ψ_{n+2p+1,p}[h] = Φ¹(R₂ᵖh)/p! (ring functions, first-order cost).
  *Proof.* ψ_{k,p}[h] = [Nᵖ(Φh)]_{k,0}/p! = [Φ(N_𝓗ᵖh)]_{k,0}/p!. N_𝓗 = R₂ + (degree-raising by ≥ 3), so N_𝓗ᵖh has
  lowest degree n + 2p with part R₂ᵖh there, and the degree-(n+2p) part of Φ(g) is the degree-(n+2p) part of g. If Φ
  respects parity, N_𝓗ᵖh has no part of degree n + 2p + 1, and the degree-(n+2p+1) part of Φ(g) is Φ¹ of the
  degree-(n+2p) part of g, log-free. ∎
  The identity is a theorem; its evaluation and the non-vanishing are for p ≤ 4. Checked against data not used in
  the construction: ψ₃₁ = Φ¹(R₂1) equals `psi31` of `src/FockExpansion.jl`; ψ₄₂ = ½R₂R₂1
  equals Z²(π − 2)(5π − 14)/(180π²)(ρ⁴ − 8|q1×q2|²) (Liverts–Barnea 2015, eq. (19) of arXiv:1505.02351, there
  attributed to Abbott–Maslen 1987); and (`leading_logs.py`, Z₁ = Z₂ = Z, λ = 1)

      ψ₆₃ = −Z³(π−2)(5π−14)/(170100π³) · (q1·q2)·2·[(741π − 2276)(r1⁴ + r2⁴) + (2224 − 714π)(r1² + r2²)r12²
              + (3704 − 1218π)r1²r2² + (357π − 1112)r12⁴],       ψ₈₄ ≠ 0 (in `out_leading_logs.txt`).

  So N⁴Φ(1) ≠ 0: the pole order of the Mellin symbol at degree 2p reaches p for p ≤ 4 in every gauge (the maximal
  logs are gauge independent). Whether NᵖΦ(1) ≠ 0 for all p is open. Codex recomputed ψ₆₃ with its own integration
  code, and the audit recomputed ψ₆₃ and ψ₈₄ with a third integrator and ψ₅₂ = Φ¹(ψ₄₂) (`audit/out_a5_leading.txt`,
  `audit/out_a8_subleading.txt`): exact agreement. Literature (`../symmetry_literature`,
  `out_compare_liverts_krivec.txt`): ψ₆₃ and ψ₈₄ were published first by Liverts–Krivec, Atoms 10 (2022) 135
  (arXiv:2209.09053; also ψ₇₃, ψ₉₄, ψ₁₀,₅, not evaluated here) and agree with ours exactly; our closed ψ₅₂ sums the
  Legendre series they leave unsummed for its Z² part. The theorem itself is partially known (their one-step
  projection recursion, case by case; Abbott–Maslen 1987 §4.3 not read).
* **What N gives** (beyond the recursion code of the repo): (1) the theorem above — leading and sub-leading logs
  in closed form at first-order cost, the easy end of the recursion; (2) conventions: ln ρ → ln(ρ/ρ₀) acts as
  e^{−ln ρ₀ N}, which says how a₂₁, a₄₀, a₄₂ shift between papers (a₂₁ by ln ρ₀ × the coefficient of ψ₂₁, etc.);
  (3) the gauge-independent obstruction R₂ used in Proposition 2; (4) a check for any Fock code:
  ψ_{k,1} + 2ψ_{k,2} ln ρ + … must itself be a solution, with seed R₂h + …. It gives no constant that does not
  need the same integrals, no S → P° information, and nothing about the physical eigenfunction. This is Frobenius theory at a regular singular point with operator coefficients; no novelty is
  claimed for the mechanism, and the closed forms for p = 3, 4 are Liverts–Krivec's (above).

**Proposition 2 (obstruction).** Let λ ≠ 0 and (Z₁, Z₂) ≠ (0, 0) be real, Φ any so(3)-equivariant dressing, and
X ∈ 𝔤 (complex coefficients allowed). If [X_Φ, N] = 0 then X ∈ so(3).

*Proof.* [X_Φ, N] = Φ[X, N_𝓗]Φ⁻¹. Write X = X₋₁ + X₀ + X₁ by degree. The lowest-degree component of [X, N_𝓗] is
[X_d, R₂] for the lowest d with X_d ≠ 0, and R₂ is the same for every Φ (also for K breaking parity). The steps
are applied in order: translations are excluded, then X₀ is shown to be a rotation and subtracted exactly, then
X₁ is tested. With R₂1 = α q1·q2 + β(r1² − r2²),
α² + 4β² = 2λ²(π − 2)²(Z₁² + Z₂²)/(9π²) ≠ 0:
(d = −1) [a·∂₁ + b·∂₂, R₂]1 = (2βa + αb)·q1 + (αa − 2βb)·q2 = 0 forces a = b = 0.
(d = 0) X₀ = Y + cθ, Y ∈ so(6): [X₀, R₂]1 = (Y + 2c)Q, Q := R₂1 = qᵀ(M ⊗ 1₃)q, M = [[β, α/2], [α/2, −β]]. YQ = −2cQ
with c ≠ 0 would make M ⊗ 1 nilpotent, but M² = (β² + α²/4)·1; so c = 0 and Y stabilizes Q. M is real symmetric
with eigenvalues ±(β² + α²/4)^{1/2}, each of multiplicity three on ℝ⁶, so the stabilizer is so(3) ⊕ so(3) =
span(L_i, W^{(M)}_i), W^{(m)} := Σ m_ab q_a × ∂_b.
On 𝓗₁: [W^{(M)}_1, R₂]q1_1 = −λ²(π − 2)(q1×q2)_1[((π − 4)(Z₁² + Z₂²) + (22π − 56)Z₁Z₂) q1_1
− ((π + 4)Z₁² + (3π − 4)Z₂²) q2_1]/(90π²) ≠ 0 (recomputed independently by Codex). The map
(Non-zero for all real (Z₁, Z₂) ≠ 0 because the q2_1 coefficient (π + 4)Z₁² + (3π − 4)Z₂² is positive
definite.) The map w ↦ [w·W^{(M)}, R₂] is so(3)-equivariant on the irreducible ℂ³, so its kernel is 0. So X₀ ∈ so(3), which commutes
with N_𝓗 (equivariance), and
(d = 1) the six polynomials [K_μ, R₂]1 are linearly independent: rank 6 over ℚ(π) at three sample couplings
(`obstruction.py`), and for every ratio Z₁ : Z₂ by Codex's certificate (`codex/review2_checks.py`: by covariance
two columns suffice; the 2×2 minors of their 16×2 coefficient matrix have gcd 1 over ℚ(π)[Z₁, Z₂], both axes
included). ∎

Real couplings are used in d = −1 and d = 0 (Z₁² + Z₂² ≠ 0, definiteness); nothing is claimed for complex charges.
Equivariance of Φ is used once, to subtract X₀ ∈ so(3) before the d = 1 step, and cannot be dropped from the
statement: for Φ′ = Φe^{cK_μ} (a legitimate non-equivariant gauge) and X = e^{−cK_μ}L_ie^{cK_μ} = L_i − c[K_μ, L_i]
∈ 𝔤 ∖ so(3), X_{Φ′} = L_i commutes with N (audit, F2). For non-equivariant Φ the operator statement "X_Φ commuting
with N is a rotation" is neither proved nor refuted.

Controls (`out_obstruction.txt`): λ = 0 gives zero everywhere; total rotations commute.

**What distinguishes helium.** Not the existence of Φ, not the closure of the dressed algebra, not the infinite
order of Φ (free motion with E ≠ 0 already has that). It is N, through the commutators [X_d, R₂] above, whose
structure constants are the Fock constants — e.g. ∂_Φ annihilates Φ(1) but
[∂_{q1,Φ}, N]Φ(1) = Φ(α q2 + 2β q1 + higher degree) ≠ 0. This is a local formal invariant, not a classification of
non-local symmetries.

**Verdict on question 3.** Bookkeeping, as far as this construction goes. A dressed S → P° map exists for every
choice of Φ and every vector operator on 𝓗; none is canonical (gauge 1 + K); those coming from the conformal
algebra are, for any so(3)-equivariant Φ, not log-free graded operators (proved) and not differential on sectors (conditional, §3); evaluating
one by this construction costs the full P° recursion (no lower bound on other algorithms is claimed). The
canonical non-differential symmetry found, e^{2πiθ}, is the standard monodromy: it organizes the log structure
(it is the recursion relabelled) but stays inside each (L, parity) sector; it is not shown to be the only one.

## 5. What a reader of the earlier studies should keep

| class of operators | symmetries of helium modulo H |
|---|---|
| differential, analytic or log coefficients ([SF], [SFA]; their hypotheses) | P(L̂) |
| formal symbols algebraic in (q, p) ([SP]; shell regularity) | functions of L |
| Mellin, entire in θ, acting on formal polyhomogeneous series (larger domain) | contains e^{2πiθ}: identity on single-valued functions, e^{2πiN} on log-bearing series |
| Mellin, meromorphic in θ, degree-completed | H is a unit: the quotient is zero. What remains is extra structure, not elements of the quotient: (𝒮_H, filtration, N) |
| arbitrary endomorphisms of local analytic solution germs | everything (not an operator class) |

## 6. Thread B: the tower above algebraic symbols (short)

Notation of `../symmetry_pseudo` (D = p·∂_q, {·,·}, W_j with DW_j = V_j, K_orbit).

* **Logs lift B1 (proved, one line).** For every free invariant F(p, M), D{F, W} = {F, DW} = {F, V}: s¹ = {F, W}
  for W = W₁ + W₂ + W₁₂. The coefficient of the logarithm of W₁ in {F, W₁} is (Z₁/4){F, a}/a^{3/2}, a = p1²; B1 is
  exactly its vanishing, one condition per Coulomb term (`tower.py` 1: evaluated at one rational point for three
  F's, one satisfying B1; the proof is the Jacobi identity and does not need it). The coefficient is relative to
  the normalization log[(B₁ + √a r1)/(B₁ − √a r1)] (∼ 2 ln t), consistent with the residue (Z/2){F, a}/a^{3/2} of [SP]. The log is
  the Coulomb drift of the impact parameters M.
* **Elliptic integrals are what a lift of Theorem 2 would require (argued, not constructed).** The transport equations D s^j = (source) are solved by
  integration along the orbit; the obstruction {f, I_c} of [SP] becomes the monodromy of s² around the cycle c.
  The class needed at order Z₁λ for F satisfying B1: integrals of the three kinds on y² = Q₁Q₁₂ (with the logs
  noted in [SP] §3), and the periods I_c as D-invariant, branch-dependent functions on phase space. If F violates
  B1 the second-order sources already contain logs. No closed all-orders symbol algebra is defined here.
* **Third order (counted, not computed).** For Z₁Z₂λ ≠ 0 and generic orbits ℂ(t)(√Q₁, √Q₂, √Q₁₂) is a (ℤ₂)³ cover of ℙ¹ branched over 6 points:
  genus 5, with Jacobian isogenous to E₁ × E₂ × E₃ × Jac(y² = Q₁Q₂Q₁₂) (three elliptic curves and one genus-2 curve).
  The sources at order three contain the second-order primitives, so the integrals are in general iterated
  (depth 2); for Z₂ = 0 there are still two radicals (genus 1) and only the depth grows.
* **The all-orders series is the wave map.** With base point t = +∞ on real orbits, s^j = −∫₀^∞ (source)(q + tp) dt
  is the Dyson series of the pullback of F to asymptotic data (the inverse wave map, on non-collision scattering
  orbits): each term is integrable for F = f(p) (sources O(t⁻² lnᵏt)), log-divergent for F depending on M — unless F
  passes B1 (e.g. functions of L) or the Dollard modification is used. Convergence of the series is not addressed. Checked for hydrogen (`tower.py` 2): the
  algebraic p∞ of [SP] is conserved along the numerically integrated flow (10⁻²¹) and is the limit of p(t); its
  Taylor coefficients s¹, s² in Z equal the first and second Dyson integrals from t = +∞ (10⁻²¹, 10⁻¹⁶; the base
  point −∞ misses by O(1)); s^j(q + tp, p) → 0 as t → +∞; one orbit, two orders. (The test orbit is near threshold,
  k² = p² − 2Z/r ≈ 0.05 at Z = 0.3, which is why |p(t) − p∞| at t = 50, 400 does not yet show the 1/t law; the Taylor
  coefficients at Z = 0 are unaffected.) So algebraicity of p∞ is a property
  of one-centre Kepler motion, not of the series.
* **Quantum (recalled).** Dollard 1964: modified wave operators for Coulomb; Dereziński, Ann. Math. 138 (1993)
  427–476: asymptotic completeness for long-range N-body systems including Coulomb (the Annals text was not read;
  the statement used is Dereziński–Gérard 1997, Thm 6.15.1, read: for decay μ > √3 − 1 the modified channel wave
  operators satisfy Ω_a*Ω_a = 1^{pp}(H^a), Ω_aΩ_a* = 1_{Z_a}(P^±), Ω_aH_a = HΩ_a, L² = ⊕_a Ran Ω_a; see
  `../symmetry_literature` §C). Our deduction, not a cited result: channel by channel, Ω_a^±A₀Ω_a^±* commutes with H
  and lives on Ran 1_{Z_a}(P^±), for bounded A₀ commuting with H_a (the channel a_max is the bound states); not a
  classification. That their symbols are the series above is not shown.

## 7. Status

| statement | status |
|---|---|
| Proposition 1 (Φ = FP of the Neumann series; parity bound ⌊j/2⌋ on poles/logs; freedom 1 + K; R₂ independent of it) | proved (written) |
| Class 𝒮_H = regular formal class; resolvent solution is the regular one | argued (standard elliptic regularity); boundedness and convergence of actual solutions are separate; FHOS and Morgan recalled |
| First order closed forms; second order: ring solutions for 5 pairs, inconsistency for Zλ, R₂ on five seeds | exact (sympy); identical to Codex's independent tables |
| Fock's ψ₂₁, `psi31` of the repo, Liverts–Barnea ψ₄₂ reproduced; ψ₆₃, ψ₈₄ | exact; ψ₆₃ recomputed by Codex and by the audit, ψ₈₄ by the audit (independent integrators); ψ₄₂ checked against Liverts–Barnea 2015 eq. (19) and ψ₄₂, ψ₆₃, ψ₈₄ against Liverts–Krivec 2022, who published ψ₆₃, ψ₈₄ first: equal (`../symmetry_literature/out_compare_liverts_krivec.txt`); closed ψ₅₂ sums their Legendre series |
| Exact S⁵ integration code | checked against 2D quadrature (10⁻¹⁵…10⁻¹⁸, `out_sectors_check.txt`); Codex's code independent |
| Hydrogen: Φ = ₁F₁; ladders; Aψ_l = l∇_Φψ_l + γ_l(l+1)/(2l+1) K_Φψ_l (input l; l = 0 and γ_l = 0 conventions in §3); the audit proved the Runge–Lenz identity symbolically in l | radial identities exact, symbolic in l, to r⁷; Cartesian identity exact at rational points for l ≤ 3; Codex: same formula, with a uniqueness proof |
| Two nuclei: log-free dressing to all orders; R₂ only from Zλ for all n | proved (transmutation recursion); dressed ∂ formula for two nuclei argued |
| H a unit in the degree-completed meromorphic Mellin calculus (generic s); H⁻¹S₀H = S₀ + H⁻¹[S₀, V] for [S₀, Δ] = 0 | proved as formal identities; not a formula on resonant solutions |
| [H, N] = 0, N canonical, N_𝓗 = R₂ + …, log ladder | proved (written) |
| Proposition 2 (so(3)-equivariant Φ only): translations, dilation, so(6) | proved for real couplings, given the exact R₂ tables (n = 1 commutator recomputed by Codex) |
| Proposition 2: special conformal | proved for all ratios Z₁ : Z₂, computer-assisted (Codex's gcd certificate; ranks at three couplings here) |
| ψ_{n+2p,p}[h] = R₂ᵖh/p!, ψ_{n+2p+1,p}[h] = Φ¹(R₂ᵖh)/p! | theorem, all p (proof in §4); partially known (Liverts–Krivec 2022; Abbott–Maslen 1987 §4.3 not read) |
| NᵖΦ(1) ≠ 0 | evaluated exactly for p ≤ 4; all p open |
| N₄1 = harmonic part of ψ₄₁ (phase-14 constants + E term), in the gauge of `src/` | not computed here; verified by the audit (`audit/AUDIT.md` §2) |
| No differential realization of non-rotational S_Φ on sector blocks | **conditional**: density of Fock solutions and realization on convergent germs (neither proved) + [SFA] Theorems 2′, A′ |
| No formula of finite order in the couplings for S_Φ | **not shown** (Codex's dissent accepted; the claim is withdrawn) |
| Image of dressed ∂_{q1} through ρ³ ln ρ | exact through degree 2 and the log; degree-3 log-free Zλ part: existence only |
| Thread B: logs lift B1 | proved (Jacobi); formula evaluated at one rational point |
| Thread B: elliptic class at second order (F satisfying B1); genus 5 at third (generic orbits) | argued / counted |
| Thread B: hydrogen p∞ = Dyson series from t = +∞ | checked numerically through second order on one orbit |
| Scattering theory | Dereziński–Gérard Thms 6.6.1, 6.15.1 read (`../symmetry_literature` §C); Dollard 1964 abstract only; Ω_aA₀Ω_a* is our deduction |
| Closed form of the Zλ log-free terms; Jordan type of N; centralizer of N in End(𝒮_H); unconditional non-differentiability; finite coupling truncation; density/convergence for general sectors; non-graded realizations; an all-orders enlarged symbol class; complex charges | open |

Files (`~/.venvs/sao/bin/python`): `sectors.py` (S and P° calculus, exact S⁵ integrals), `sectors_check.py`;
`dressing.py` → `out_dressing.txt`; `obstruction.py` → `out_obstruction.txt`; `leading_logs.py 4` →
`out_leading_logs.txt`; `hydrogen.py` → `out_hydrogen.txt`; `tower.py` → `out_tower.txt`; `compare_codex.py` →
`out_compare_codex.txt`; `figure_data.py`, `figure.py` (`~/.venvs/r4/bin/python`) → `symmetry_dressing.png`.
Codex: `codex/INDEPENDENT_1.md` and scripts, `codex/REVIEW_2.md`. Record: `COLLAB.md`.
