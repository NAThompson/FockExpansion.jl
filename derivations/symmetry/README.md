# Symmetry methods for the helium S-state equation: is there a better coordinate system?

    [−½Δ₆ − Z/r1 − Z/r2 + λ/r12 − E] Ψ(r1, r2, r12) = 0        (λ = 1, infinite nuclear mass)

![Rays, the two parabolic nets, and the series about a ray](symmetry.png)

## Verdict

**No.** Within the class of all differential operators of order ≤ 2 (which covers Lie point
symmetries, R-separation with any multiplier, any gauge factor, multiplication of the equation
by any function, hence Stäckel / coupling-constant-metamorphosis exchange of E, Z, λ), the
helium S-state equation has **no symmetry at all** beyond multiples of itself, at the physical
E, at E = 0, and for generic couplings. So for the goals in the task:

* (i) **Separation: none, full or partial.** Not one variable separates in any coordinate
  system. As soon as one nuclear term and the 1/r12 term are both present the symmetry algebra
  is empty. With one "axis" of Coulomb terms only, the separable system is unique and is the
  known one: (r1, r2, θ) for E, −Z/r1, −Z/r2; (r12, |r1+r2|, angle) for E, 1/r12.
* (ii) **Simpler free constants: no.** In the new picture the Fock constants are exactly the
  coefficients of harmonic polynomials of ℝ⁴; that count is the dimension of the local
  solution space and no coordinate change alters it. The picture explains the logarithms
  (and reproduces Fock's −Z(π−2)/(3π) to 22 digits) but does not remove them.
* (iii) **Infinity: no.** Infinity is an irregular singular point of rank 1 in 1/ρ (rank ½
  in the Kelvin variable), direction dependent, with the two nuclear rays running into it.
  The only system that separates the channel exponentials at λ = 0 is (r1, r2, θ), which
  `../outer_resum`, `../outer_cc`, `../outer_whittaker` already use.
* (iv) **A convergent expansion about another submanifold exists and was tested**: the
  series in r1 about the electron–nucleus ray. No logarithms; free data one function
  F_l(r2) per partial wave; measured radius of convergence r1 = r2. It is a continuation
  from the ray and amplifies data error (1e-6 → 1e-5 at r1 = r2/4, 1e-3 … 1e-2 at
  r1 ≥ 0.75 r2 for r2 ≥ 1), so it is a structural result, not a better numerical method.

What is gained is a cleaner frame: the S-state problem is a zero-energy Schrödinger problem
in flat ℝ⁴ in which **E is a Coulomb charge at the origin** and the three Coulomb terms are
line charges on three coplanar rays. The starting observation is correct (one inessential
slip, see §1). One published statement is contradicted: Turbiner–Miller–Escobar-Ruiz say that
their metric (15) (three equal finite masses) is not conformally flat; `tme_check.py` finds its Cotton tensor zero,
as for the fixed-nucleus metric here (§1, §7).

Everything marked **verified** was checked by a script here; outputs are in `out_*.txt`.
Python needs sympy/mpmath (not in the system Python; a venv was used). Maxima is installed
but was not needed. No PSLQ was used.

| file | content |
|---|---|
| `verify_reduction.py` | item 1: the reduction, Cotton tensors, H³ and flat-3D forms, general masses |
| `symmetry_ops.py` | items 2–3: all symmetry operators of order ≤ 2, every subset of couplings |
| `extras.py` | curvature invariants (independent proof of no point symmetry), Runge–Lenz identification, polynomial form, Kelvin, behaviour at a ray |
| `fock_resonance.py` | item 4: Fock's log coefficient from the ℝ⁴ resonance |
| `ray_series.jl` | item 5: the series about the ray r1 = 0, tested against the Hylleraas function |
| `tme_check.py` | curvature of the metric (15) of arXiv:1611.08157 |
| `figure.py` | the figure |

## 1. The reduction (verified)

w = (r1² − r2², 2 r1·r2, 2|r1×r2|) = (r1² − r2², 2r1r2 cos θ, 2r1r2 sin θ), |w| = r1² + r2² = ρ².

    Δ₆Ψ = 4|w| Δ₄Ψ,     Δ₄ = ∂₁² + ∂₂² + ∂₃² + (1/w3)∂₃
    Δ₄Ψ = U Ψ,   U = (V − E)/(2|w|),
    r1² = (|w| + w1)/2,   r2² = (|w| − w1)/2,   r12² = |w| − w2.

* Symbolically: the Hylleraas form of Δ and 4|w|Δ₄ agree on r1^a r2^b r12^c for symbolic
  a, b, c (every coefficient of the polynomial in a, b, c vanishes exactly at 6 rational
  points); numerically on a Hylleraas-type function with a log term to 3e-49 (50 digits,
  20 points).
* Correction to the starting observation: the orbit-volume weight is ∝ w3/|w|, not
  |w|^{1/2} w3. The stated operator and everything after it are right.
* Equivalent forms, both verified: with Φ = w3Ψ, Δ₄Ψ = w3⁻³(Δ_{H³} + 1)Φ on the upper
  half-space model of hyperbolic 3-space (the plane w3 = 0 of collinear configurations is
  its boundary; origin and infinity are two boundary points and the three Coulomb rays are
  three meridians joining them); with χ = √w3 Ψ,

      (Δ₃ − Ũ)χ = 0,   Ũ = U − 1/(4w3²)        (flat ℝ³; used for all symmetry computations).

* Free extras. Triplet S: same equation, Ψ odd under w1 → −w1. Arbitrary masses: with
  mass-scaled Jacobi vectors x, y the kinetic operator is again Δ₆ and every
  |c1x + c2y|² = ½(c1²+c2²)|w| + ½(c1²−c2²)w1 + c1c2 w2 (verified), so each two-body distance
  vanishes on a ray of the plane w3 = 0; finite nuclear mass only changes the angles between
  the three rays. States with L > 0 do not reduce this way.
* E-term. Δ₁ + Δ₂ = 4|w|Δ₄, Δ₁ − Δ₂ = −4A₁, ∇₁·∇₂ = −2A₂ with
  A_i = w_iΔ₄ − 2(w·∇)∂_i − 3∂_i, the Runge–Lenz operators of the 4D Coulomb problem
  (verified to 1e-37). So the free two-electron problem at energy E is the zero-energy 4D
  Coulomb problem with charge −E/2, restricted to SO(2)-invariant functions; this is the
  "Coulomb in D ↔ oscillator/free in 2D−2" duality for D = 4, extended from radial to
  SO(2)- resp. SO(3)-invariant functions.
* In the coordinates (s = |w|, w1, w2), which are linear in the ρ_ij = r_ij² of
  Turbiner et al., 4|w|Δ₄ = 4s(∂₁² + ∂₂² + ∂_s²) + 8(w1∂₁ + w2∂₂)∂_s + 12∂_s (verified).

## 2. Symmetries (determining equations solved; verified numerically at 40 digits)

**Setting.** H = Δ₃ − Ũ. An operator S of order ≤ 2 is a symmetry if HS = RH for some
operator R. This definition is unchanged by χ → e^g χ and by H → fH, so it contains: Lie
point symmetries (for a linear equation they are first-order operators ξ·∇ + f, apart from
superposition and scaling of χ; standard, Ovsiannikov/Olver/Bluman–Kumei, recalled, not
re-derived), second-order symmetries, R-separation in the Kalnins–Miller sense, and the
freedom to choose which of E, Z, λ plays the separation constant.

**Reduction to linear algebra.** The top-order terms of HS = RH force the symbol of S to be
a conformal Killing tensor of flat ℝ³. Modulo f·H these are spanned by products of the ten
conformal generators X_a = ξ_a·∇ + σ_a/2 (ΔX_a = (X_a + 2σ_a)Δ; checked in the script). With
S = Σc_ab X_aX_b + Σd_a X_a + W(x), HS = RH is equivalent to

    ∇W = F := −a·∇Ũ − ½(b̃ − b)Ũ,      div F + a:∇∇Ũ + b̃·∇Ũ + (c̃ − c₀)Ũ = 0,

(a, b, c₀) the coefficients of S and (a, b̃, c̃) those of S with X_a → X_a + 2σ_a. The
conditions curl F = 0 and the scalar equation are linear in the 65 unknowns (c, d). They were
evaluated at 36 random points and the null space taken by SVD. In every case the singular
values split into ≈1e-40 and ≥ 8e-3. 20 null vectors are always the trivial S = fH + const.

| couplings present | first-order | second-order (mod first-order, mod fH) |
|---|---|---|
| none (Δ₄ on SO(2)-invariant functions) | 6 = so(3,1): P₁, P₂, M₁₂, D, K₁, K₂ | 19 |
| E | 1: M₁₂ | 6 |
| Z₁ (E = 0) | 0 | 2 |
| λ (E = 0) | 0 | 2 |
| Z₁, Z₂ (E = 0; also Z₁ = Z₂) | 0 | 2 |
| E, Z₁ | 0 | 2 |
| E, λ | 0 | 2 |
| E, Z₁, Z₂ (generic and Z₁ = Z₂ = 2) | 0 | 2 |
| Z₁, λ (E = 0) | 0 | **0** |
| E, Z₁, λ | 0 | **0** |
| Z₁, Z₂, λ (E = 0), generic and helium | 0 | **0** |
| E, Z₁, Z₂, λ generic; helium at E₀; H⁻ | 0 | **0** |

Reading the table:

* Kinetic part. The point symmetries are the conformal maps of ℝ⁴ that commute with the
  rotation in φ, i.e. the Möbius group of the plane w3 = 0, = isometries of H³. None of the
  five generators other than M₁₂ lifts to a point symmetry of Δ₆ in ℝ⁶ (the centraliser of
  SO(3) in the conformal algebra so(7,1) is only so(2) ⊕ so(1,1)): translations and
  inversions in the w-plane are symmetries of the reduced equation only. 19 = 21 − 2: the
  symmetric square of so(3,1) minus its two Casimirs (one is ≡ H, one vanishes on scalars).
* The E term keeps M₁₂ (the rotation mixing r⃗1 and r⃗2) and six second-order operators:
  A₁, A₂ above, M₁₂², and three SO(2)-invariant quadratics of the so(4) of ℝ⁴.
* Every Coulomb term breaks all point symmetries, also at E = 0 (degree −3/2 against the
  −2 needed for dilation). Independent check (`extras.py`): the point symmetries of H are the
  Killing vectors of the invariant metric |Ũ||dx|²; the Jacobian of its three curvature
  invariants has rank 0 (kinetic only), 2 (E only), 3 (all cases with a Coulomb term), so no
  Killing vector exists.
* Coulomb terms on one axis leave exactly two second-order operators. They are the known
  commuting pair (h₁ − h₂ and L₁² for the nuclear axis; the analogous pair in r⃗1 ± r⃗2 for the
  1/r12 axis). Since the whole space is that pair, **the separable system is unique**.
* Two different axes: nothing survives, with or without E.

**Non-existence statement.** For Z₁Z₂λ ≠ 0 or Z₁λ ≠ 0, at E = 0 and E ≠ 0, generic and
physical couplings: there is no operator S of order ≤ 2 with HS = RH other than S = fH +
const. Consequently no coordinate system on the three-dimensional space of (r1, r2, r12)
admits regular separation or R-separation, full or of a single variable, for the equation or
for the equation multiplied by any function; no gauge factor changes this. The class is
"operators of order ≤ 2 with coefficients analytic on an open set". The proof is the exact
reduction above plus a numerical rank (gap of 38 orders of magnitude).

**Not covered.** Symmetry operators of order ≥ 3 (none are expected: classical helium is
chaotic; not computed here). Nonclassical (conditional) symmetries: for first-order
conditions built from a conformal vector field the condition reduces to the classical one,
because H(Xχ) = −(XŨ + 2σŨ)χ on solutions; for general vector fields the determining
equations are nonlinear and were not attempted. For a linear equation every solution defines
one, so the notion does not restrict anything by itself.

## 3. Partial separation (follows from the table; verified)

| what separates | coordinates | in ℝ⁴ | singular set | residual |
|---|---|---|---|---|
| E, −Z/r1, −Z/r2 | r1, r2, θ | parabolic about the w1 axis: ξ = \|w\| + w1 = 2r1², η = \|w\| − w1 = 2r2², polar angle θ about that axis | the two rays ±e₁ and the origin | 1/r12 = [(ξ+η)/2 − √(ξη) cos θ]^{−1/2} |
| E, 1/r12 | r12, \|r⃗1+r⃗2\|, angle between r⃗1−r⃗2 and r⃗1+r⃗2 | parabolic about the w2 axis: \|w\| − w2 = r12², \|w\| + w2 = \|r⃗1+r⃗2\|² | the ray +e₂ and its opposite | −Z/r1 − Z/r2, 2r1,2² = \|w\| ± w1 |
| E only | hyperspherical about any axis, parabolic about any axis of the w1–w2 plane, and others (6 operators) | 4D Coulomb at zero energy | origin | all three Coulomb terms |
| one nuclear term and 1/r12 (with or without E, with or without the other nucleus) | none | | | |

So no system "diagonalises two of the three rays plus the energy" unless the two rays are
the opposite pair ±e₁. Reason in the picture: a Coulomb term on a ray is separable only in
parabolic coordinates about that ray, and parabolic systems about different axes share no
second-order operator.

## 4. Singularities in the w picture

* **Origin** (verified at lowest order). U = |w|^{−3/2}u(ω) − E/(2|w|), u = ρV/2. With
  Ψ = Σ|w|^{k/2}ψ_k: [Δ_{S³} + (k/2)(k/2 + 2)]ψ_k = uψ_{k−1} − (E/2)ψ_{k−2}. The left operator
  is singular exactly for k = 2l, on the SO(2)-invariant harmonic polynomials of degree l in
  w (l + 1 of them; ⌊l/2⌋ + 1 even in w1 for the singlet). The Coulomb terms shift the degree
  by ½, the kinetic resonances sit at integer degree, so every second order meets one. A
  resonant component is absorbed by h_l log|w| since Δ₄(h_l log|w|) = (2l+2)h_l/|w|². At
  k = 2 the harmonics are w1, w2 and the coefficient of w2 log|w| is ⟨Y, uψ₁⟩/(4⟨Y, Y⟩),
  Y = w2/|w|: computed −0.12112674254414 for Z = 2, equal to Fock's −Z(π−2)/(6π) to 2e-22
  (Z = 1, 2, 3). The Fock constants are the coefficients of the harmonic polynomials h_l(w).
  Logs cannot be removed by an analytic change of variables; they are forced by the
  half-integer degree of the potential against a flat Laplacian.
* **Rays** (verified): near the ray r1 = 0, U → −Z/(ρ d), d = 2r1r2 the distance from the
  ray in ℝ⁴ (ratio 1 − 2e-7 at d = 1e-3). A codimension-3 line with a 3D Coulomb
  singularity of charge Z/ρ: regular singular, Kato cusp Ψ ≈ 1 − Z d/(2ρ) = 1 − Z r1, no
  logs (§5).
* **w3 = 0**: not singular in ℝ⁴ (the axis of the SO(2)).
* **Infinity** (Kelvin identity verified; the rest inferred). With y = w/|w|² and
  Ψ = |y|²Φ: Δ_yΦ = [|y|^{−5/2}u(ω) − (E/2)|y|^{−3}]Φ. Irregular, rank ½ in |y| = ρ⁻², rank 1
  in 1/ρ; the 4D Kelvin inversion is the 6D inversion ρ → 1/ρ. It is not an isolated
  irregular point of the usual kind: the exponent is direction dependent
  (Ψ ~ exp(−κ_n r1 − (Z/n) r2) channel by channel), and the two nuclear rays end in it. The
  divergence of the 1/r> series measured in `../outer_resum` (Borel singularities at κ_n − κ₁)
  is a Stokes phenomenon between these exponentials and is unchanged by any change of
  variables analytic at infinity. Since §2 leaves (r1, r2, θ) as the only system with
  commuting operators for E and a nuclear ray, there is no other system in which the channel
  exponentials separate. The Gailitis–Damburg dipole operator is an approximate symmetry to
  O(R⁻³) only (recalled, not computed).

## 5. Series actually attempted

**(a) About the origin in the w picture.** It is the Fock series (|w|^{k/2} = ρ^k), with the
constants as in §4. Nothing new numerically; lowest resonance verified.

**(b) About the ray r1 = 0** (`ray_series.jl`, `out_ray_series.txt`). For r1 < r2,

    Ψ = Σ_l P_l(cos θ) Σ_{n≥l} r1^n f_{n,l}(r2),
    [n(n+1) − l(l+1)] f_{n,l} = −2Z f_{n−1,l} − (D_l + 2Z/r2 + 2E) f_{n−2,l}
                                + 2 Σ_{k,l'} C(k,l',l) r2^{−k−1} f_{n−2−k,l'},

D_l = d²/dr2² + (2/r2)d/dr2 − l(l+1)/r2², P_kP_l' = ΣC(k,l',l)P_l. The indicial factor
vanishes only at n = l, where the right side is empty (triangle rule), so there are no
logarithms and the free data are F_l(r2) = f_{l,l}(r2), l = 0, 1, 2, …: the wave function on
the ray (l = 0) and its partial-wave cusp amplitudes. Everything else follows by
differentiation in r2. The Fock constants reappear as the coefficients of the small-r2
expansions of the F_l.

Test: F_l taken from the N = 504 Hylleraas function (E error 2.8e-12), whose Taylor
coefficients in r1 are finite sums of r2^p e^{−ζr2} and are handled exactly (320-bit),
40 orders.

* Measured: f_{1,0} = −Z F₀ holds for the Hylleraas function to 3e-6 at r2 = 1 (its own
  cusp error); recurrence and Hylleraas coefficients agree to 4e-5, 1e-3 at n = 2, 3 and
  differ at order one for n = 6 … 16 (a variational function is not a local solution to
  high order), and agree again to 1e-6 at n = 40 where both are dominated by the 1/r12
  branch point.
* Measured: a_n = max_l|f_{n,l}|r2^n has a_n^{1/n} = 0.72, 0.82, 0.86, 0.89 at n = 10, 20,
  30, 40 and a₄₀/a₃₉ = 0.975 (r2 = 0.5; 0.81, 0.86, 0.89, 0.91 and 0.973 at r2 = 2): consistent with
  radius of convergence r1 = r2. Inferred: this is the distance to the triple collision
  r2 = 0 and to the e–e cusp at r1 = r2 e^{±iθ}.
* Measured: the summed series reproduces the Hylleraas value to 1e-6 … 3e-5 at r1 = r2/4,
  4e-6 … 2e-3 at r2/2, 8e-6 … 2e-2 at 0.75 r2, 4e-5 … 0.1 at 0.9 r2 (worse at larger r2),
  and for r1 ≤ r2/2 the error is the same at N = 20, 30, 40. Inferred: it is the 1e-6 error
  of the ray data amplified by the continuation, not truncation.

So (iv) holds, with a caveat that decides its usefulness: this is continuation of an
elliptic solution from a codimension-3 axis (like recovering an axisymmetric potential from
its axis values) and is ill conditioned by itself. It would need to be combined with a
condition at r1 = r2.

## 6. Equivalence, Lie-algebraic form, hidden structure

* Invariants. Under change of variables, gauge and multiplication by a function, the
  operator is characterised by: the conformal class of its symbol (flat: Cotton tensor 0,
  verified), no magnetic 2-form, and the weight-−2 density Ũ, equivalently the metric
  |Ũ||dx|². H is equivalent to a Helmholtz or constant-curvature Laplace operator iff that
  metric has constant curvature. For helium its three curvature invariants are functionally
  independent (rank 3, §2), so the operator is rigid: not equivalent to any operator with a
  continuous symmetry.
* Lie-algebraic form. 4|w|Δ₄ in (s, w1, w2) is the gl(4)/sl(4) Lie-algebraic operator of
  Turbiner et al. (it lowers the polynomial degree by one). The Coulomb terms are not
  polynomial in these variables. In (r1, r2, r12) with the gauge factor
  exp(−Zr1 − Zr2 + r12/2), r1r2r12·(H − E) has polynomial coefficients and all Coulomb poles
  cancel (the Hylleraas fact), but it raises the degree by up to 3 and preserves no
  finite-dimensional space of polynomials: a polynomial × this factor cannot solve the
  equation because of the ρ² log ρ term (inferred from §4, not a separate computation). No
  gauge factor analytic in (r1, r2, r12) changes that.
* Hidden structure. The so(4,2)-type structure is that of the E term alone (§1): seven
  operators, of which the Coulomb terms on one axis keep two and helium keeps none.

## 7. Literature (what was opened)

* A. V. Turbiner, W. Miller Jr., M. A. Escobar-Ruiz, "Three-body problem in 3D space: ground
  state, (quasi)-exact-solvability", arXiv:1611.08157 (J. Phys. A 50 (2017) 215201); full
  text read. Known from it: the S-state kinetic operator in ρ_ij = r_ij² with coefficients
  linear in ρ, eq. (13); its metric (15); the sl(4,ℝ) form (26); the first-order symmetry
  L₁ (19), which is M₁₂ here. **Disagreement:** below eq. (31) they give
  R_s = (41τ₁² − 84τ₂)/(12τ₁(4τ₂ − τ₁²)) and state that the Cotton tensor is nonzero, "so the
  space is not conformally flat". For the matrix (15) as printed I find Cotton tensor
  identically 0 and R = 9/τ₁ (exact rational arithmetic at three points; `tme_check.py`:
  neither reading of (15), contravariant or covariant, reproduces their R_s). The helium
  analogue has Cotton 0 and R = 6/ρ², the cone over a sphere of radius ½. The same statement
  is repeated in arXiv:1707.01324 (d dimensions; read through ar5iv, first 100k characters).
  They do not treat Coulomb potentials.
* R. Montgomery, "The three-body problem and the shape sphere", arXiv:1402.0841: seen only as
  a search-result summary, which quotes the shape-space metric |dw|²/(2|w|). So conformal
  flatness of shape space and the coordinates w are known in celestial mechanics.
* Not found in what I searched (one search, so no claim of novelty beyond that): the identity
  Δ₆ = 4|w|Δ₄ on S states, the reading of E as a 4D Coulomb charge with A₁, A₂ = Δ₁ − Δ₂,
  ∇₁·∇₂, the so(3,1) point symmetry of the reduced kinetic operator, the table of §2, and
  the uniqueness statements of §3.
* Recalled, not opened: Fock (1954), Morgan (1986) on the Fock expansion; Kalnins–Miller on
  R-separation and conformal symmetries; Eastwood (2005) on symmetries of the Laplacian;
  Gailitis–Damburg (1963); Baouendi–Goulaouic (1973) on Fuchsian Cauchy problems.

## 8. What failed or was not done

* No coordinate system for goals (i)–(iii); see above.
* The ray series does not give a usable solver by itself (§5).
* The comparison in §5 uses the Hylleraas function, not `../k4/fock_spectral.jl`; the Fock
  solver was not run. A test with ray data from the Fock series would remove the 1e-6 floor
  at small r2.
* I could not reproduce or explain the curvature formula printed by Turbiner et al.
* Third- and higher-order symmetries, and general nonclassical symmetries, were not computed.
* The asymptotic statements at infinity (§4) are inferred from the structure and from the
  measurements in `../outer_resum`; nothing new was computed there.

## What I would try next

1. Use the ray data as unknowns: Ψ in the wedge r1 < r2 is determined by F_l(r2); impose
   symmetry/regularity at r1 = r2 as the equation for the F_l. That is a one-dimensional
   (in r2) coupled problem per l, without logs, and its small-r2 expansion is the Fock series.
2. Exploit the 19 + 6 symmetries of the kinetic part: an integral transform built on so(3,1)
   (Poisson/Helgason transform on H³ from the boundary plane w3 = 0, where all three
   singular rays live) turns the equation into one on the plane with the Coulomb terms as
   multiplication by functions singular on three lines through 0.
3. Third-order symmetries at E = 0 by the same linear-algebra method (84 conformal Killing
   3-tensors), to close the remaining gap in the non-existence statement.
