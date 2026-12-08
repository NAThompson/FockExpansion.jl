# Independent audit of Theorem 1 (ℝ⁶), README §1–§2

Auditor: a separate Claude agent, not the author. §2 was rederived from the README and from the fuller [AO] text
(`git show a9726f0:derivations/symmetry_all_orders/README.md`) before `codex/`, `COLLAB.md`, `audit/` or
`checks.py` were opened. `checks.py` is not used as evidence anywhere below. Nothing outside this directory was
modified; nothing committed.

## Verdict

**Theorem 1 holds as stated.** I found no wrong step and no missing hypothesis. Seven places in the text of §1–§2
are underexplained or loosely worded (list at the end, most serious first); two of them — the definition of s¹₁ and
the regularity claim in B2 — are needed for the argument to be correct as written and should be fixed in the text.
None changes the statement. Nothing found affects Theorem 1′ / Lemma E1′.

Z₂ is not used anywhere (it only enters the r2 character, which is never looked at). No rotation covariance of the
coefficients is used: the candidates in my B2 computation are arbitrary monomials p^α L^β.

## Per-step table

D = derived by hand independently; C = confirmed by my own exact computation (script); R = only read.

| step | my result | how |
|---|---|---|
| grading (top degree at infinity), reduced form, "reduction does not raise the degree" | correct; needs the expansion statement (correction 3) | D |
| graded equations d, d−1, d−2; sign of {,}, of m, of (i/2)Δ_q s⁰ | correct as printed | D, C (`a1` 1a–c, generic symbols; 2a–b end-to-end on the quantum Runge–Lenz operator) |
| five radicands distinct, absolutely irreducible ⇒ Galois group (ℤ₂)⁵ | correct | D (monodromy argument for the Gram quartic), C (`a1` 3) |
| simple, pairwise distinct roots on a generic shell orbit, E ≠ 0 and E = 0 (ρ² linear) | correct | C (`a1` 4: discriminant of the product ≠ 0, exact over ℚ(i)) |
| "constant on orbits + nontrivial character ⇒ 0"; s⁰, m ∈ ℂ(q)[p] | correct, all 31 characters incl. w3 | D |
| χ₁-part of the d−2 equation is (★); Δ_q s⁰, V₂, V₁₂ do not contribute; Z₂ = 0 harmless | correct, with s¹₁ := the χ₁-isotypic component (correction 2) | D |
| B1: [D, Y] = mD on the shell, Y tangent to the shell, Dτ = m, D²P = 2Ya, D³P = 0, D(s¹₁ − τV₁) = (Z₁/2)P/Q₁^{3/2} | correct | D, C (`a2` 1 with f(p, L) + k(T−E); `a5` 1 with a non-shear-invariant free integral, nucleus and pair) |
| residue at infinity ±(Z₁/2)Ya/a^{3/2}; rationality of s¹₁ − τV₁ on z² = Q₁(t) | correct | D, C (`a2` 2) |
| Ya = Yb = Yc = 0 on the shell from Z₁ ≠ 0, λ ≠ 0, YT = 0 | correct | D |
| shear invariants = rational functions of (p, L) on M_E × ℂ³ | correct; argument written out below | D, C (`a2` 3: kernel of q ↦ L(q, p) = span of shears, rank 3) |
| {f, V₁} = Z₁(q1·u)/r1³ with u at fixed L; explicit solutions, nucleus and pair, signs | correct | D, C (`a2` 4) |
| uniqueness in the character (k only rational in p) | correct | D |
| B2 regularity at the generic point of {ℓ1·ℓ1 = 0} ∩ shell | correct; needs irreducibility and two dominance statements (correction 1) | D |
| shear trick, fibre line meets both null lines, p1×u = 0; same for the pair | correct; disc = −4a(L·p2)² | D, C (`a5` 2; `a4`: exact linear algebra, see below) |
| two so(3)'s generate so(6); fields span T_pM_E for p ≠ 0, cone included | correct | C (`a3`: dimension 15; rank 5 at three points incl. p1 isotropic on the cone) |
| f = P(L) rational ⇒ polynomial (polynomial section), homogeneous, d ≥ 0 | correct | D, C (`a5` 3: section constructed, E ≠ 0 and E = 0) |
| induction; top symbol of P(L̂) for any ordering; termination | correct | D, C (`a5` 5) |
| uniqueness of P in U(so(3)); counts 1, 4, 10, 20 | correct | D, C (`a5` 4: (p, L) dominant, rank 8 on the shell) |
| Runge–Lenz control: passes the nuclear pole condition, fails the pair condition | as predicted | C (`a2` 5) |
| brute-force certificates orders ≤ 3 (`brute_force_r6.py`, `modrank.c`) | not rerun | R |

## Independent computations (this directory)

* `a1_calculus.py` → `out_a1_calculus.txt`. Weighted star product with generic function coefficients reproduces the
  three graded equations exactly as printed in the README. End-to-end: the quantum Runge–Lenz operator commutes with
  −½Δ − Z/r in this symbol calculus and satisfies the d−2 equation with s¹ = −Zx_k/r + ip_k. Radicands: ranks 3, 3,
  3, 6 as quadratic forms; |q1×q2|² irreducible. Roots: discriminant of the product of the five orbit polynomials
  ≠ 0 at a rational shell point (degrees 2, 2, 2, 2, 4) and at an isotropic point over ℚ(i) (degrees 2, 2, 2, 1, 4).
* `a2_transport.py` → `out_a2_transport.txt`. B1 chain; residue coefficient P₂/a^{3/2}; shears; both explicit
  solutions with u, ω taken at fixed L; Runge–Lenz: f = (p1×ℓ1)_k gives s¹₁ = −Z₁q1_k/r1, (q1×u)·ℓ1 = q1_k|ℓ1|² and
  (p1×u)·ℓ1 = p1_k|ℓ1|² (both vanish on the divisor), and Y|v|² ≠ 0 (fails B1 for the pair). f = p1² passes the
  nuclear test (s¹₁ = 2V₁) and has a pole on the pair divisor; f = p1·p2 has a pole on the nuclear divisor.
* `a3_so6.py` → `out_a3_so6.txt`. The six generators span 6 dimensions, their brackets close at 15 = dim so(6).
  The six alone have rank 4 at a generic p; the generated algebra has rank 5 = dim M_E, also on the cone.
* `a4_b2_linear.py` → `out_a4_b2_linear.txt`. **The discriminating test of B2.** All polynomials f(p, L) with
  deg_p ≤ D_p, deg_L ≤ D_L (up to 840 unknown coefficients, no invariance assumed); the linear conditions
  "(q1×u)·ℓ1 = 0 on {ℓ1·ℓ1 = 0} ∩ shell" (points sampled on both sheets, L = L(q, p)) against the claimed
  conclusion "p1×u = 0 on M_E × ℂ³" (L independent), exact ranks mod 998244353, E = 7/2 and E = 0:

  | (D_p, D_L) | candidates | pass nuclear test = satisfy p1×u = 0 = ℂ[p2, L] + (T−E)ℂ[p, L] | same for the pair | both tests = ℂ[L] + (T−E)ℂ[p, L] |
  |---|---|---|---|---|
  | (2, 1) | 112 | 44 | 44 | 8 |
  | (2, 2) | 280 | 110 | 110 | 20 |
  | (3, 1) | 336 | 108 | 108 | 32 |
  | (3, 2) | 840 | 270 | 270 | 80 |
  | (4, 1) | 840 | 252 | 252 | 116 |

  In every case nullity(test) = nullity(test ∪ conclusion) = the dimension of the exhibited space (a lower bound),
  so the pole condition is equivalent to the rotation condition on these candidate spaces, and with both couplings
  nothing survives but P(L) modulo T − E. Identical at E = 0. This uses the explicit formula (verified in `a2`) but
  not the geometric argument of B2.
* `a5_geometry.py` → `out_a5_geometry.txt`. B1 identities when Ya ≠ 0; disc_γ|ℓ1 − γπ|² = −4a(L·p2)²; kernel of
  p ↦ L(q, p) and its Gram determinant ρ²|q1×q2|²; polynomial section; rank of d(p, L) on the shell = 8;
  L₁⋆L₂ = L₁L₂ + (degree 1).

## The missing lines

**(i) Grading.** For a ∈ 𝔽₆ write a = Σ_χ r_χ g_χ, g_χ ∈ ℂ(q); a(sq) has a Laurent expansion in s⁻¹ whose
coefficients are homogeneous elements of 𝔽₆ of integer degree (r1, r2, r12, ρ: 1; w3: 2), with a largest degree.
deg is a valuation, the associated graded ring is the commutative domain (gr 𝔽₆)[p], and HS = RH is compared
degree by degree (deg R = deg S). ∂_q commutes with the Galois group, which acts on coefficients only (Cartesian p).

**(ii) Shear invariants.** For p1, p2 independent, q ↦ L(q, p) has rank 3 (p1^⊥ + p2^⊥ = ℂ³) and its kernel is the
span W_p of the shears. Take a section σ(p, L), linear in L and rational in p; f(p, L) := s⁰(σ(p, L), p) is rational
on M_E × ℂ³ and s⁰ = f(p, L(q, p)) on the shell, because s⁰(·, p) is W_p-invariant. f is rational, not polynomial,
in p because σ is; any rational extension of f off M_E may be used: it changes k, and u by g·p1, ω by g·v, the
explicit solution by gV₁ (resp. gV₁₂), and neither p1×u nor v×ω.

**(iii) B2 regularity.** On the shell, (q1×u)·ℓ1/|ℓ1|² = −r1s¹₁/Z₁ − k. Here r1s¹₁ ∈ ℂ(q)[p]; k = (s⁰ − f)/(T − E) is
regular wherever s⁰ and f are (the shell is smooth off p = 0 and s⁰ − f vanishes on it); u is regular where f is.
So the right side is regular off {G(q) = 0} ∪ {B(p, L(q, p)) = 0}. The divisor Z = {ℓ1·ℓ1 = 0} of the shell is
*irreducible*: ℓ1·ℓ1 = 0 iff p1 ∈ span(q1, n), n an isotropic vector of q1^⊥; the pairs (q1, [n]) form an irreducible
variety (a plane bundle over the conic of isotropic lines), and Z is fibred over (q1, [n], α, β, q2) by the quadrics
p2·p2 = 2E − α²Q₁. Z dominates q-space (p1 = αq1 lies in it for every q) and (p, L)-space (next item), so it lies in
neither {G = 0} nor {B = 0}. Over a generic (p, L) the fibre of Z is two planes {q⁰_± + (αp1, βp2)}; if one of them lay
in {G = 0} for generic (p, L), {G = 0} ∩ Z would have dimension 8 + 2 = dim Z, contradicting irreducibility. So both
planes contain points where the numerator must vanish.

**(iv) The fibre.** Under q ↦ q + γ(p2, p1), ℓ1 ↦ ℓ1 − γπ, and |ℓ1 − γπ|² is quadratic in γ with leading
coefficient π·π and discriminant −4a(L·p2)², a function of (p, L): for a, π·π, L·p2 ≠ 0 there are two distinct
roots, giving two independent null vectors n_± spanning p1^⊥ (nondegenerate since a ≠ 0). u = u(p, L) is the same at
both; (p1×u)·n_± = 0 and p1×u ∈ p1^⊥ give p1×u = 0. The pair is the same statement after the orthogonal change
((q1 − q2)/√2, (q1 + q2)/√2), which preserves T and L.

**(v) so(6).** What is used is infinitesimal: the generated fields span T_pM_E at every p ≠ 0 (rank 5), so d_pf = 0
on the regular locus of f(·, L), and M_E is irreducible.

**(vi) Degree of P.** s⁰ − P(L) = k(T − E); splitting by homogeneity in q, every component P_j, j ≠ d, has
P_j(L) ∈ (T − E), hence P_j = 0 because (p, L) maps the shell dominantly onto M_E × ℂ³. So P = P_d ≠ 0 and d ≥ 0;
degrees are integers, so the induction stops after at most d + 1 steps.

**(vii) Uniqueness.** A nonzero x ∈ U(so(3)) of PBW degree n has grading-degree-n symbol P_n(L) ≠ 0, not in (T − E);
the top symbol of AH is a⁰(T − E). So x̂ ∉ {AH}: this proves faithfulness and uniqueness together. The same with the
ordinary principal symbol (P_n(q×p) is not divisible by p·p) gives the counts 1, 4, 10, 20 by order.

## Corrections to the README text (most serious first)

1. **B2, "its poles lie on hypersurfaces G(q) = 0 or B(p, L) = 0, and ℓ1·ℓ1 is neither".** Not sufficient as
   written: what is needed is that the divisor of the *shell* is irreducible and dominates both q-space and
   (p, L)-space, and that *both* null points of a generic fibre are regular points (item iii). (`checks.py` 2 tests
   irreducibility of ℓ1·ℓ1 as a polynomial on ℂ¹², which is a different statement.) Add items (iii), (iv).
2. **Step A / B1, "the r1-odd part".** s¹₁ must be the component of character χ₁ (odd in r1, even in r2, r12, ρ, w3),
   as in [AO]. With the literal reading (all characters odd in r1) "s¹₁ − τV₁ is √Q₁ × (rational in t)" is false.
3. **§1 Grading.** State the expansion at infinity and that degrees are integers (item i); elements of 𝔽₆ are not
   finite sums of homogeneous elements. "The top-degree symbol of S_red is the remainder …" holds when that
   remainder is nonzero; otherwise the degree drops.
4. **"s⁰ = f + k(T − E)".** Say that f is extended off M_E, that k is rational (not polynomial) in p, and that the
   choice of extension is immaterial (item ii). The uniqueness argument only needs rationality along orbits.
5. **Genericity in B2.** List the conditions: a ≠ 0, π·π ≠ 0, L·p2 ≠ 0 (pair: |v|² ≠ 0, L·(p1 + p2) ≠ 0); all hold
   on a dense open subset of M_E × ℂ³, cone included.
6. **"homogeneous of degree d ≥ 0"** and **"after finitely many steps"**: add item (vi).
7. **"transitive on M_E ∖ {0}"**: replace by, or add, the infinitesimal statement (item v). Uniqueness: item (vii).

## Theorem 1′ (symmetry_full_analytic §4, Lemma E1′)

Nothing above affects it. E1′ already takes the r1-odd part as the single character χ ("odd in r1 only"), which is
correction 2; corrections 1 and 5 apply to its use of B2 verbatim (the divisor and the fibre are the same). I read
§4 but did not audit E1′ itself (Lemma F, the residue of dc⁰, the algebraicity step).

## Not checked

* `checks.py` line by line (deliberately not used); `brute_force_r6.py`, `ckt_degree_bound_r6.py`, `modrank.c`: not
  rerun, not reviewed. `first_order_r6.py`: not rerun.
* Theorem 2 (§3), §4–§6, Lemma E1′ and Theorem 1′ beyond the remark above.
* `a4` covers polynomial candidates f(p, L) in the listed degree ranges at one prime and two energies; rational
  f and higher degrees rest on the written argument. Irreducibility of Z (item iii) is by hand, not by computer.
* Not machine-checked.
