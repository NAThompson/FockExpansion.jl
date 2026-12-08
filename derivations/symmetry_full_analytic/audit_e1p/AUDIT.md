# Independent audit of README Part 1 (§1–§5): Theorem 1′, Lemma E1′, ST₆, Lemma Z, Lemma F

Auditor: independent agent (Fable), 2026-12-06. Target: `../README.md` §1–§5 as of that date. Own view formed from
the README and [SF] before reading `codex/` and `COLLAB.md`. Nothing outside this directory was edited.

## Verdict

**Theorem 1′, Theorem A′ and Lemma E1′ hold as stated.** No step is wrong. Every step of §1–§5 was rederived; the
reuse of [SF] Steps A, B1, B2 inside E1′ stays within what those steps prove (details in §2.6). There are six
corrections to the text, none changing a statement; the most serious is a wrong phrase ("c⁰ is a scalar of degree 0")
and a missing normalisation of an additive constant. One optional simplification was found (§3): π₁(U) is abelian,
so 𝖧 = H¹(U′) is spanned by dlog r1, dlog r2, dlog r12 and the character-odd part of c⁰, which the D₀ > e₁ case
works to control, is always exact in 𝒪 (this rests on two further cited theorems and is not needed).

Part 2 is not affected: it cites Part 1 only through the §1 Corollary (rederived here, correct) and the graded
decomposition "as in §4" (correct); Lemma E1ˢ already carries the wording that correction 1 asks for in E1′.

## 1. Per-step table

| step | result | how |
|---|---|---|
| FT_d: P(k) injective for all k ≠ 0, isotropic included | correct: ℂ[ξ]/(\|ξ\|²) is a domain for d ≥ 3, ξ·k has degree 1 so is not in (\|ξ\|²); "reduced" is only a choice of basis of 𝓡_n (\|ξ\|² is monic in ξ₁) | derivation; exact ranks `a2_ft.py` (d = 3, 4, 6, n ≤ 4, three isotropic k; exhaustive over 𝔽₁₃³) |
| FT_d: Nullstellensatz + Cramer | correct; Q_α(k) has degree N − 1 | derivation |
| FT_d: smallest N = 2n + 1 | confirmed for d = 3 (n ≤ 3), d = 4 (n ≤ 2), d = 6 (n = 1 over ℚ; n = 2: no solution of degree 5, mod p, rigorous) | exact computation `a2_ft.py`; general n: Eastwood, on trust, not needed |
| §1 Corollary (matrix, lower-order couplings) | correct: Γ[σ] is of order 0 in σ, so order-N derivatives are combinations of order ≤ N − 1: a linear connection on (N − 1)-jets | derivation |
| ST₆ (a), (b) | correct; the forcing forms continue along paths in U′, stay closed by continuation of the identity, so primitives continue | derivation |
| ST₆ (c) | correct: the top symbol of any element of V_k is a polynomial whatever the lower parts do, so γS − S ∈ V_{k−1} | derivation |
| ST₆ (d), Grothendieck | correct. U′ is irreducible (Q₁, Q₂, Q₁₂ have independent square classes), smooth (étale over U), affine, Ω¹(U′) = 𝒪·dx. dg is a closed regular algebraic form whose analytic class is 0 because g is a global holomorphic function on U′; injectivity of H¹_dR(U′) → H¹(U′^an) gives h ∈ 𝒪 with dh = dg. No growth condition on g is needed (it follows); single-valuedness on U′ is exactly the hypothesis used | derivation; theorem on trust |
| §3: V an algebra, T subalgebra, Γ′ by automorphisms, V^{Γ′} = T | correct ({AH} is a two-sided ideal in the symmetries; (d) with G = 0 gives 𝒪 ⊂ 𝔽₆, then [SF] Thm 1) | derivation |
| §3: τ, bimodule map, 𝖧 ⊗ T | correct (Hom(Γ′, T) = 𝖧 ⊗ T because Γ′ is finitely generated) | derivation |
| Lemma Z | correct. Kostant applies (sl₂ semisimple); highest-weight vectors of 𝖧 ⊗ U are e^k·(𝖧 ⊗ ℂ[C]); π is ℂ[C]-linear and trace preserving | derivation; trace formula exact for k ≤ 7, 2j ≤ 14, `a1_lemmaZ.py` |
| §3 Consequence | correct; f_i = C^{n_i} from the expansion of ζ ∈ 𝖧[C] in powers of C; the forcing is over 𝒪 | derivation |
| Lemma F | correct, any E, any d ≥ 3 | derivation; exact test with no structure assumed, `a3_lemmaF.py` |
| E1′: graded decomposition, ι_Eul ω^{(−1)} constant | correct (Cartan: 𝓛_Eul ω = d ι_Eul ω for closed ω) | derivation; `a4_forms.py` |
| E1′: "c⁰ of degree 0", "graded equations hold as they stand" | conclusion correct, phrase wrong: c⁰(sq) = c⁰(q) + ε log s, ε = ι_Eul ω^{(−1)}. Repair in §2.4 | derivation |
| E1′: D₀ > e₁ (where c⁰ enters, B1 residue, B2 uniqueness, Lemma F on B·(ℓ1·ℓ1)·δ) | correct, one constant to normalise (§2.6) | derivation |
| E1′: D₀ = e₁, D₀ < e₁, induction on k, E = 0 | correct | derivation |
| §5 assembly, Theorem A′ | correct | derivation |
| order ≤ 1 instance (V₁ = T₁, hence no S′ over 𝔽₆ with S′ + c a symmetry unless c ∈ 𝔽₆ + ℂ) | confirmed | exact computation `a6_first_order.py` |

## 2. The derivations, with the lines the README leaves out

### 2.1 FT_d
𝓡 = ℂ[ξ]/(|ξ|²); for d ≥ 3 the form is irreducible, 𝓡 is a domain, and a nonzero linear form is nonzero in 𝓡. So
P(k) has rank h = dim 𝓡_n at every k ≠ 0; isotropy of k plays no role. Minors, Nullstellensatz and Cramer as
written. The sentence on the smallest N is right (M = coker Pᵀ is a finite-length graded module, M_N is dual to
the solutions homogeneous of degree N) and is not used: any N does.

### 2.2 ST₆
(d) needs one line the README has only in the sector version: first right-reduce G (G = G′H + G_red, G′ and G_red
over 𝒪 because the ∂₁²-coefficient of H is −½), replacing R by R + G′. The descent from order N − 1 to order 0
repeats the same zero-period argument at each order.

### 2.3 §3 and Lemma Z
The sub-bimodule is 𝓘 = τ(𝒲) ≅ 𝒲/T. ad x = (left − right multiplication), so 𝓘 is ad-stable without any statement
about V; local finiteness is that of U(so(3)). A highest-weight vector of weight 2k in 𝖧 ⊗ U is e^kζ with
ζ ∈ 𝖧 ⊗ ℂ[C] (the harmonic part of U(sl₂) contains each V_{2k} once). The projection to ad-invariants maps 𝓘 to
itself, is ℂ[C]-linear, and tr(π(u)|V_j) = tr(u|V_j) because the other isotypic components lie in [𝔤, U]. f^ke^k is
positive semidefinite on V_j and nonzero iff 2j ≥ k. Both sides of the formula are polynomials of degree ≤ k in C
and agree at more than k + 1 values (`out_a1.txt`).

Distinct degrees: write the element of 𝓘 ∩ 𝖧[C] as Σ_n χ_n Cⁿ and keep the n with χ_n ≠ 0.

"No c_i ∈ 𝔽₆ + ℂ": a loop in U′ can be moved off the poles and branch loci of a given element of 𝔽₆ (real
codimension 2); continuation along it is a Galois conjugation, of finite order, and c ↦ c + χ(γ) has finite order
only if χ(γ) = 0.

### 2.4 E1′: the grading (correction 1)
Eul c⁰ = ι_Eul ω^{(−1)} =: ε is a constant, not necessarily 0 (c = log r1: ε = 1). So c⁰(sq) = c⁰(q) + ε log s; c⁰ is
not of degree 0 for the valuation of [SF §1]. Two equivalent repairs:

(i) *No grading of c⁰ at all.* With G := −Σ_i [H, c_i] f_i(C) = Σ_i (∇c_i·∇ + ½Δc_i) f_i(C), which is over 𝒪,

    HS = RH   ⇔   HS′ − R′H = G,     R′ := R − Σ c_i f_i(C) over 𝔽₆ (right division of HS′ − G by H).

This is an identity over 𝔽₆ and is compared degree by degree as in [SF]. After absorbing g_i, κ_i, the top degree
of G is e₁ − 1, with symbol i(Dc₁⁰)P₁(L). With d := deg S′ the graded parts are those of [SF §2] plus

    degree e₁ − 1:   the term (Dc₁⁰)·P₁(L)  (moved to the left: D(a + c₁⁰P₁) with a the degree-e₁ part of S′).

So for d ≥ e₁ + 2 nothing changes; for d = e₁ + 1 the d − 2 equation reads D(s′¹ + c₁⁰P₁) ≡ {s⁰, V} + mV + (i/2)Δs⁰;
for d ≤ e₁ the degree e₁ − 1 equation is D(a + c₁⁰P₁) ≡ 0 mod (T − E), a possibly 0. These are exactly the three
cases of the README (D₀ > e₁ ⇔ d > e₁, and then D₀ = d; the cases D₀ = e₁ and D₀ < e₁ are a ≠ −c₁⁰P₁ and
a = −c₁⁰P₁ of the last equation, and Lemma F settles both at once).

(ii) *Generalised grading.* Grade by generalised eigenvalues of Eul ((Eul − j)^M a = 0). Generalised eigenspaces
multiply, ∂_q lowers the degree by one, s^j (log s)^m are independent, so the expansion of an identity is unique
and c⁰ sits in degree 0. Then the README's sentence is true with "generalised degree 0".

In both forms c⁰ enters only through dc⁰ ∈ 𝒪·dx (D(c⁰P(L)) = (Dc⁰)P(L)), and m = i(ρ¹ − s¹) is free of it.

### 2.5 E1′: characters
The equations involve dc⁰ only, and dc⁰ ∈ 𝒪·dx splits over the 8 characters of (r1, r2, r12), each part closed.
c⁰_χ := a primitive of (dc⁰)_χ. For χ ≠ 1 fix its constant by the requirement below (2.6); constants in the trivial
character are symmetries κ·f₁(C).

### 2.6 E1′, case D₀ > e₁: what is reused from [SF] and why it does not leak
* Step A (s⁰, m ∈ ℂ(q)[p]) uses the degree d and d − 1 equations only: no c.
* (★) in the character χ₁: D(s′¹₁ + c⁰_{1,χ₁}P₁) ≡ YV₁ + mV₁, present only if d − 1 = e₁ (e₂ ≤ e₁ − 2: no other c_i).
* B1. [SF] needs: the 1/t coefficient at t = ∞ of the left side of D(s¹₁ − τV₁) = (Z₁/2)P/Q₁^{3/2} is zero on a
  generic shell line. For the algebraic part this is as in [SF] (√Q₁ × rational is meromorphic at t = ∞). For the
  new part, ω := (dc⁰)_{χ₁} is homogeneous of degree −1 and regular at the point p ∈ U (generic p ∈ M_E has
  Q₁(p1)Q₂(p2)Q₁₂(p1 − p2) ≠ 0, also on the cone E = 0, and 𝒪 has no pole on ρ = 0), so
  ω_{q+tp}(p) = t⁻¹ω_{p+q/t}(p) = t⁻¹(ι_Eul ω)(p) + O(t⁻²), and ι_Eul ω is the χ₁-component of a constant: 0.
  P₁(L) is constant on the line. So Ya = 0 as before; same for χ₁₂. (`a4_forms.py`: the expansion on seven forms;
  a control with a pole through the direction shows the genericity of p is needed.)
* Shear invariance, s⁰ ≡ f(p, L): s⁰ only.
* B2 needs s¹₁ − kV₁ = Φ on the shell, i.e. δ = 0, and regularity of s¹₁ off {G(q) = 0} ∪ {B = 0}. [SF] gets δ = 0
  from "r1 × rational and flow invariant"; that is not available for δ = r1·A + c⁰_{1,χ₁}P₁(L). The README's
  repair is right: a := B(p, L)^M (ℓ1·ℓ1) δ is a polynomial in p (B^M clears the denominators of k and of
  u = ∂f/∂p1), B(p, L) and ℓ1·ℓ1 are flow invariants, Da vanishes on the shell hence lies in (T − E). Lemma F:
  red(a) = r1·red(A₁) + c⁰_{1,χ₁}·red(A₂) has polynomial coefficients, A₁ ∈ ℂ(q)[p], A₂ = B^M(ℓ1·ℓ1)P₁(L) ∉ (T − E)
  ((p, L) maps the shell dominantly to M_E × ℂ³). One coefficient reads r1α + c⁰_{1,χ₁}β = γ with β ≠ 0, α ∈ ℂ(q),
  γ a polynomial: **c⁰_{1,χ₁} ∈ ℂ(q)(r1) directly** (the detour through "algebraic ⇒ minimal polynomial" is
  correct but not needed). Its differential is r1-odd, so c⁰_{1,χ₁} = r1·α′ + κ. **Choose the primitive with κ = 0**
  (correction 2): otherwise δ = κP₁(L) ≠ 0 is a flow invariant and "δ = 0 as in [SF]" fails as written. With κ = 0,
  δ is r1 × rational and flow invariant: 0. Then s¹₁ is r1 × ℂ(q)[p] and B2 applies verbatim.
* f = P(L), homogeneous of degree d: s⁰ only. Subtract P(L̂): S′ changes, the c_i do not, d drops.

So Steps A, B1, B2 are used on exactly the data they were proved for (s⁰ algebraic; s¹₁, s¹₁₂ of the form
r × ℂ(q)[p] once the Lemma F step is done; residue statement supplied separately for the one new term).

### 2.7 Lemma F
a_red = Σ_{j ≤ J} a_j by p-degree, D a_red = m(T − E), deg m ≤ J − 1. Degree j + 1: Da_j = m_{j−1}T − E·m_{j+1}.
j = J and j = J − 1: right side ≡ 0 mod T, so a_J, a_{J−1} are reduced conformal Killing tensors: polynomials.
Then m_{J−1} = Da_J/T is a polynomial; inductively the forcing −E·m_{j+1} is polynomial, FT gives polynomial N-th
derivatives of the analytic a_j, so a_j is a polynomial, and m_{j−1} = (Da_j + E·m_{j+1})/T is one. ∎
Test (`out_a3.txt`): unknown reduced a with power-series coefficients, exact ranks over ℚ. The formal solution
space is exactly the polynomial invariants: d = 3, E = 1: 7, 26, 70 for J = 1, 2, 3 (= polynomials of degree ≤ J in
p and q×p modulo p·(q×p) and T − E); d = 3, E = 0: 11, 46, 130 (= 1 + 10 + 35 + 84 conformal Killing tensors);
d = 4, E = 1: 11, 60. Nothing appears in q-degree above 2J.

### 2.8 Cases D₀ ≤ e₁, induction, Theorem A′
D(a + c₁⁰P₁) ≡ 0 mod (T − E) and Lemma F give α + c₁⁰β = γ with β ≠ 0 a polynomial, α ∈ 𝔽₆: c₁⁰ ∈ 𝔽₆. Then
c₁f₁(C) = (g₁ + c₁⁰)f₁(C) + κ₁f₁(C): first term into S′, second a symmetry; k drops. Distinct degrees are used once:
no c_i, i ≥ 2, in degree ≥ e₁ − 1. Theorem A′: right division by H is unique and stays in the ring 𝔽₆[c].

## 3. A simplification (not needed; rests on two more cited theorems)

**Γ = π₁(U) ≅ ℤ³.** A generic affine 2-plane section of U has the same π₁ (Zariski; Hamm–Lê). It is the complement
of three smooth conics which, with the line at infinity, form a nodal curve in ℙ² (`a5_plane.py`: three random
rational planes, exact: conics smooth, pairwise 4 simple intersections, no triple point, transversal to and disjoint
on the line at infinity; the strata of Σ of codimension ≥ 3 are missed). By Deligne–Fulton π₁ of the complement of
a nodal curve is abelian, hence ℤ⁴/(2, 2, 2, 1) ≅ ℤ³. (Check: one cone in ℂ³ has complement fibred by the simply
connected quadric over ℂ*; its double cover is ≃ S¹ × S² with H¹ of trivial character.)

Consequences: Γ′ ≅ ℤ³, 𝖧 = H¹(U′) = ℂ·dlog r1 ⊕ ℂ·dlog r2 ⊕ ℂ·dlog r12. Every closed ω ∈ 𝒪·dx is
Σ a_j dlog r_j + dg, g ∈ 𝒪. So in §3 and E1′ one may take c_i = Σ_j a_{ij} log r_j: c⁰ has trivial character, the
term c⁰_{1,χ}P₁(L) in the case D₀ > e₁ is absent, and that case is [SF §2] verbatim. The README's treatment of
c⁰_{1,χ} is correct and covers the general statement of E1′ without this fact.

## 4. Corrections to the README text, most serious first

1. **§4, "every c_i = c_i⁰ is a scalar of degree 0 for the grading of [SF §1]".** False when ι_Eul ω^{(−1)} ≠ 0
   (log r1). Replace by: "Eul c_i⁰ is a constant, possibly nonzero; c_i⁰ enters only through dc_i⁰: HS = RH is
   HS′ − R′H = Σ(∇c_i·∇ + ½Δc_i)f_i(C) over 𝔽₆, R′ = R − Σc_if_i(C), whose right side has top degree e₁ − 1 and
   symbol i(Dc₁⁰)P₁(L) there" (§2.4; §8 of the README already says this for E1ˢ).
2. **§4, D₀ > e₁, "and then δ = 0 as in [SF]".** Needs "choose the primitive c⁰_{1,χ} odd in r1 (no additive
   constant)"; with a constant κ, δ = κP₁(L) ≠ 0.
3. **§4, same bullet.** "c⁰_{1,χ} is algebraic, hence in 𝔽₆ + ℂ (differentiate its minimal polynomial…)" can be
   replaced by the direct statement: a coefficient of red(a) reads r1α + c⁰_{1,χ}β = γ, so c⁰_{1,χ} ∈ ℂ(q)(r1).
   Say that B is taken to a power clearing the denominators of k and of u = ∂f/∂p1, and that
   B(ℓ1·ℓ1)P₁(L) ∉ (T − E).
4. **§4, cases.** State D₀ := top degree of the reduced S (for D₀ > e₁ it is the top degree of S′), and that the
   two cases D₀ = e₁, D₀ < e₁ are one equation D(a + c₁P₁) ≡ 0 (a = 0 allowed).
5. **§2 (d).** Add "right-reduce G first (R absorbs the quotient)", as in the sector version of §7.
6. **§3.** Add how the f_i arise (powers of C in ζ ∈ 𝖧[C]) and that Hom(Γ′, T) = 𝖧 ⊗ T uses finite generation of
   Γ′. "ad L̂ … is locally finite on V" is true but not used: Lemma Z is applied inside 𝖧 ⊗ T.

Optional: add §3 above (𝖧 is three-dimensional) as a remark.

## 5. Not checked, and taken on trust

* [SF] Theorem 1 and the internals of its Steps A, B1, B2 (formulas for τ, P, Φ, the null-plane argument, the
  so(6) generation), and the Laurent-expansion grading of 𝔽₆ in [SF §1]: taken as given, as instructed. I checked
  only that E1′ feeds them the data they require.
* Cited theorems: Grothendieck's comparison theorem, Kostant's decomposition, Eastwood (not needed); and for §3 of
  this audit only: the Zariski/Hamm–Lê section theorem and Deligne–Fulton. The genericity of the plane in
  Hamm–Lê was checked only through the normal-crossing conditions listed.
* No computation tests E1′ above order 1 directly. A direct test "S′ + c·f(C) is not a symmetry" over analytic
  germs is the statement V_n = T_n; I did it for n = 1 (`a6_first_order.py`); n ≤ 3 is the brute force of
  [SF §5], not rerun. The D₀ > e₁ mechanism is verified by derivation plus the tests of its two new ingredients
  (Lemma F, the 1/t coefficient).
* N = 2n + 1 beyond the cases listed; d = 6, n = 2 at degree 4 is mod p (upper bound only).
* `checks.py`, `ktop*.py`, Codex's scripts and proofs (Lemma E_T read after the fact, for comparison only; it
  treats forms over 𝔽₆ with poles on ρ = 0, which Part 1 does not need), all of Part 2 beyond the §1 Corollary and
  a reading of E1ˢ for dependence on E1′ (none).
* Nothing is machine-checked.

## 6. Files

`a1_lemmaZ.py` → `out_a1.txt` (trace formula); `a2_ft.py` → `out_a2.txt` (FT injectivity, minimal N);
`a3_lemmaF.py` → `out_a3.txt` (Lemma F, ≈ 6 min); `a4_forms.py` → `out_a4.txt` (Euler contraction, 1/t coefficient);
`a5_plane.py` → `out_a5.txt` (nodal plane section); `a6_first_order.py` → `out_a6.txt` (order ≤ 1). Python:
`~/.venvs/sao` (sympy 1.14, python-flint 0.9).
