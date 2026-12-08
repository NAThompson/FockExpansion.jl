# Non-differential symmetries of the two-electron operator: algebraic symbols

    H = −½Δ₆ − Z₁/r1 − Z₂/r2 + λ/r12 − E   on ℝ⁶ ∋ (q1, q2),     h = T − E + V its symbol,  T = ½(p1² + p2²)

**Verdict.** No. For Z₁λ ≠ 0 helium has no symmetry with an algebraic symbol beyond functions of L⃗ (Theorem 2), and
none that maps S states to states of any other symmetry, P° or Pᵉ in particular (Theorem 3, in the quotient calculus
of `../symmetry_full` §3; its last step was rewritten after the first audit, checked by Codex, and confirmed by the
independent follow-up audit `audit/AUDIT_2.md`). All statements are about formal symbol expansions, not about operators on a function
space. Runge–Lenz-type objects (symbols with poles on the radial sets q ∥ p) do exist to first order in the
couplings for *every* leading symbol f(p, L) — this is where the differential theorem of `../symmetry_full` stops
being an obstruction — but at second order the cross term Z₁λ must be integrated over a free orbit on which both
r1 and r12 are square roots: the curve y² = r1(t)² r12(t)² has genus 1, and the period

    ∮_c (source of s²) dt  =  {f, I_c},        I_c := ∮_c {W₁₂, V₁} dt     (D W₁₂ = V₁₂; an elliptic integral of the orbit)

vanishes for all orbits only if f = F(L) on the shell. The "kicks" ∂_q I_c are the periods of the would-be
asymptotic momenta p1∞, p2∞. With a second nucleus in place of the electron repulsion {W₂, V₁} ≡ 0 and, classically,
everything survives (two Runge–Lenz vectors, two asymptotic momenta). On the S sector the plane normal
n̂ = p1×p2/|p1×p2| is an exact *classical* integral (L = 0 motion is planar), so the classical obstruction is blind to
F(n̂); it is removed one order of ħ later by a period on the same curve. What is known to exist non-algebraically
are the asymptotic observables of scattering theory; classically their coupling expansions are these elliptic
integrals (§7, motivation only).

![elliptic curve of an orbit and the non-vanishing period](symmetry_pseudo.png)

Notation as in `../symmetry_full` (cited [SF]): {A, B} := ∂_pA·∂_qB − ∂_qA·∂_pB, D := {T, ·} = p·∂_q (free flow
q + tp, t ∈ ℂ), a = p1², b = p2², c = p1·p2, v = p1 − p2, q = q1 − q2, π = p1×p2, ℓ1 = q1×p1, B₁ = q1·p1,
L = q1×p1 + q2×p2, M := all q_ip_j − q_jp_i (free invariants), M_E = {T = E} ⊂ ℂ⁶_p, V₁ = −Z₁/r1, V₁₂ = λ/r12.

## 1. Framework (what had to be fixed is marked ▸)

* **Formal symbols.** s = s⁰ + s¹ + …, s^j(q, p) homogeneous of degree d − j in q, d ∈ ℚ, steps 1 (an algebraic total symbol has a Puiseux expansion; h
  has integer degrees, so the classes of the degree mod ℤ decouple and each is a symmetry on its own), each s^j an *algebraic*
  function on phase space (a branch, holomorphic on a dense open set). Composition
  A∘B = Σ_γ ((−i)^{|γ|}/γ!) ∂_p^γA ∂_q^γB; each term lowers the q-degree, so the calculus is well defined. The
  q-degree counts (number of couplings) + (number of ħ): V costs one degree, each ∂_p∂_q one.
* ▸ **Regularity on the shell.** Every s^j must be holomorphic at the generic point of {T = E}. Without this
  1/(T − E) is a symbol, h is invertible and every s lies in the left ideal. With it, s ≡ s′ mod the left ideal
  {a∘h} means: s⁰ − s′⁰ vanishes on the shell, k := (s⁰ − s′⁰)/(T − E) is again regular, subtract k∘h, repeat.
  "Reduced form" is replaced by restriction to the shell, order by order. "Algebraic" always means a locally
  chosen holomorphic branch at the generic shell point (the smooth part of the cone if E = 0), and the multipliers a,
  ρ obey the same regularity; the recursion is formal (no convergence is claimed).
* ▸ **What a symmetry is.** A formal expansion at spatial infinity, nothing more: no operator, domain or
  convergence is involved, and a "symmetry" acts on nothing ("maps S to P°" below is shorthand for the symbol
  identity). This is the right generality for a negative result — any operator calculus in which exact algebraic
  symbols have such expansions is covered — but the positive statements (Theorem 1b) are about formal symbols only.
* **Symmetry.** h∘s = ρ∘h for some formal ρ. Graded equations ([SF §2], valid verbatim):
  ρ⁰ = s⁰;  D s⁰ = m(T − E);  D s¹ ≡ {s⁰, V} + mV + (i/2)Δ_q s⁰ on the shell;  …
  So s⁰ is constant on shell orbits: s⁰ = F(p, M) there. Extending F off the shell as a function of (p, M) and
  subtracting k∘h gives m = 0. ▸ Step A of [SF] (characters of s⁰) is not needed and not available: there is no
  Galois action "at fixed p" on algebraic symbols. What replaces it: on a generic orbit, after the normalizations
  made below, the *sources* of the transport equations lie in K_orbit := ℂ(t)(√Q₁, √Q₂, √Q₁₂) (Q_j(t) = r_j² on the
  orbit, quadratics with distinct simple roots; F(p, M) and its derivatives restrict to constants or polynomials in
  t). An algebraic s^j itself need not lie in K_orbit (further covers are possible); if dS = ω with ω ∈ K_orbit dt
  and S algebraic, then Tr(S)/n ∈ K_orbit is also a primitive, and residues pull back multiplied by ramification
  indices. Characters are taken *orbitwise* on sources and traced primitives (d/dt commutes with
  Gal(K_orbit/ℂ(t))) (Codex, `codex/REVIEW_2.md` §3).
* ▸ **Algebraic is the whole content.** If the s^j are only required analytic near one point, every s⁰ extends to
  all orders (integrate the transport equations from a transversal: flow box; a formal local statement, not a
  global symbol or an operator). The obstructions below are
  monodromies along complex orbits: logarithms at first order, elliptic periods at second.
* **Class II**: all formal symbols as above. **Class I** ("separated"): each s^j is a finite sum
  Σ a_i(q) b_i(p, L)/(T − E)^n, a_i ∈ 𝔽₆, b_i algebraic and regular at the generic point of M_E × ℂ³_L, the sum regular
  on the shell. Used: (R) every branch is holomorphic off {G(q) = 0} ∪ {B(p, L(q, p)) = 0} for some G, B ≠ 0
  (B ≢ 0 on M_E × ℂ³; poles and branch loci of the finitely many a_i, b_i, after shell regularity has removed the
  principal parts in T − E); (χ) the components Σ a_i^χ b_i for the characters χ of 𝔽₆/ℂ(q) are well defined (they
  are the orbitwise character components, since the b_i are constant on orbits) and satisfy (R). Class I
  contains differential operators, p1×p2/|p1×p2|, 1/|p1|, algebraic F(L), and termwise (p1² − 2Z/r1)^{−1/2}.
  Class I ⊂ Class II.
* **Exact symmetries F(L̂).** For any function G the *Weyl* symbol G(L(q, p)) commutes with H exactly:
  [G(L), T]_⋆ is the Poisson bracket (T quadratic), and the order-k term of [G(L), V]_⋆ is
  Σ ∂^kG/∂L_{i₁}…∂L_{i_k} · ∇^kV(R_{i₁}, …, R_{i_k}) (L is linear in p; R_i = frozen rotation field), whose
  polarization d^k/dθ^k V(q + θ τ×q)|₀ vanishes for odd k because q_a·q_b ↦ q_a·q_b + θ²(τ×q_a)·(τ×q_b) is even
  (`calculus.py` 4). Write 𝔉[G] for the corresponding symbol (converted termwise to the left-symbol convention used
  here; the corrections have lower q-degree and stay algebraic). 𝔉[G] is the definition; it is not claimed to be a
  functional calculus G(L̂) of the non-commuting L̂_i. ▸ Degrees are not bounded below, so "induction on the
  degree" ends in a formal series Σ_j 𝔉[F_j], F_j homogeneous of degree d − j.

## 2. First order: Theorem 1 (both classes)

**Theorem 1.** (a) *(B1, any couplings.)* If s is a Class II symmetry, then s⁰ = F(p, M) on the shell with
{F, a_j} = 0 on the shell for every active Coulomb term (a₁ = p1², a₂ = p2², a₁₂ = |v|²). For Z₁λ ≠ 0:
s⁰ ≡ f(p, L) on the shell, f algebraic on M_E × ℂ³.
(b) *(Conjecture 2: true.)* Conversely every algebraic f(p, L) extends to first order:

    s¹ = s¹₁ + s¹₂ + s¹₁₂ + (i/2)(Δ_q f) B₁/a + g(p, M),
    s¹₁ = {f, W₁} = −Z₁ (q1×u)·ℓ1/(|ℓ1|² r1),   s¹₁₂ = {f, W₁₂} = λ (q×ω)·(q×v)/(|q×v|² r12),
    u = ∂f/∂p1|_L,  ω = (∂_{p1} − ∂_{p2}) f|_L,   W₁ = −(Z₁/2√a) log[(B₁ + √a r1)/(B₁ − √a r1)],  D W₁ = V₁

(W₁₂ likewise with (q, v), coupling λ; identities off the shell, `calculus.py` 1–2). The B2 obstruction of [SF] is
void in Class II: the pole of s¹₁ on ℓ1·ℓ1 = 0 is allowed. f = (p1×ℓ1)_k gives −Z₁q1_k/r1 (Runge–Lenz).
(c) *(Class I, Z₁λ ≠ 0.)* If s is Class I, then f = F(L) on the shell, F a (local branch of an) algebraic function.

*Proof.* (a) With m = 0, on a generic shell orbit {F, V₁} = (Z₁/2){F, Q₁}/Q₁^{3/2}, {F, Q₁} = {F, a}t² + …, and
(i/2)Δ_qF is constant: the source lies in K_orbit. s¹ restricted to the orbit is algebraic in t (possibly on a
further cover), so the differential (source) dt is exact on a finite cover of the curve of K_orbit; pulled back, residues are multiplied by ramification indices, so all
residues on that curve vanish. At the 2³ places over t = ∞ they are Σ_j ±(Z_j/2){F, a_j}/a_j^{3/2} with independent
signs; hence each {F, a_j} = 0 (`calculus.py` 3; a non-zero residue is a logarithm — the Coulomb phase). For Z₁λ ≠ 0
also {F, T} = 0, so F is invariant under the three shears of [SF §2 B1]: F = f(p, L). ▸ B1 survives in Class II
unchanged; only B2 is void. (b) Direct (Δ_qf is D-invariant, D(B₁/a) = 1). (c) The divisor argument of [SF §2 B2], applied to algebraic
branches: by (χ) the χ₁-component of s¹ − kV is, on every
shell orbit, the unique r1-odd solution −Z₁(q1×u)·ℓ1/(|ℓ1|²r1); by (R) it is regular at the generic point of the
irreducible divisor {ℓ1·ℓ1 = 0} of the shell, which lies in no {G(q) = 0} ∪ {B(p, L) = 0}; so p1×u = 0, likewise
v×ω = 0, and so(6) acts infinitesimally transitively on M_E: d_pf = 0 on M_E, so f = F(L) locally. What does *not*
carry over from [SF]: the conclusion that F is a polynomial and the terminating induction on the degree (both use
polynomiality in p); here F is algebraic and the reduction ends in the formal series of Theorem 2. ∎

*(R), (χ) for Class I (fill-in by the auditor, `audit/AUDIT.md` F9).* (χ) well defined: if Σ a_i(q)b_i = 0 with the
b_i/(T − E)^n constant on every free orbit, restrict to a generic orbit, where the five radicals of 𝔽₆ stay
independent (the roots of Q₁, Q₂, Q₁₂, ρ², |q1×q2|² are simple and distinct); each character component vanishes on
each orbit, hence identically. Regular on the shell: a component is an average of continuations of s along loops in
a shell orbit around one root of one radical; p, L and all b_i are constant on the loop and s is holomorphic near
it. (R): in coordinates (τ = T − E, p′ ∈ M_E) the Taylor coefficients in τ of b_i(p, L(q, p)) are sums of
(polynomial in q) × (derivative of b_i at (p′, L)), again separated; after the principal parts cancel, the
restriction to the shell is Σ a′(q)b′(p′, L) with exceptional set {G(q) = 0} ∪ {B(p, L) = 0}. Then at fixed (p, L)
the leaf meets {ℓ1·ℓ1 = 0} in two planes with ℓ1 = n_± on distinct null lines of p1^⊥, the shear q1 ↦ q1 + αp1
gives (p1×u)·n_± = 0, so p1×u = 0. (Irreducibility and dominance of the divisor: from [SF], not redone.)

**Hydrogen control (Z₁ only).** p∞ = k(kℓ×A − ZA)/(k²ℓ² + Z²), k = √(p² − 2Z/r), A = p×ℓ − Zq/r, is an exact
algebraic integral with p∞ = p + Z s¹ + Z² s² + …; `calculus.py` 5: s¹ = formula of (b) with u = e_k plus the free
invariant −(p×ℓ)_k/(√a |ℓ|²), and D s² = {s¹, V} to 140 digits. Classically (Poisson brackets) all f(p, ℓ) extend to all orders: f(p∞, ℓ); no
order-ħ term of p∞ is computed here.

## 3. Second order: Theorem 2 (ℝ⁶, Class II)

**Theorem 2.** Let Z₁λ ≠ 0 (Z₂, E ∈ ℂ arbitrary). If s is a Class II formal symmetry of top degree d, then
s⁰ = F(L) on the shell with F algebraic, homogeneous of degree d, and s ≡ Σ_{j ≥ 0} 𝔉[F_j] modulo the left ideal
of h (F_j algebraic, homogeneous of degree d − j). Conversely each 𝔉[F] is an exact symmetry. In particular
Conjectures 1 and 3 hold: nothing but functions of L⃗, in both classes; the obstruction to every other f(p, L) is
at order Z₁λ.

*Proof.* Step 1 (the mixed equation). By Theorem 1, s⁰ = f(p, L) and m = 0. Normalize s¹ modulo h first: an
arbitrary solution of the first equation differs from the explicit one of (b) by g(p, M) on the shell, and the
shell-vanishing rest is removed by subtracting k¹∘h; so s¹ is as in (b) and solves its equation off the shell. On a
generic shell orbit the degree d − 3 equation is D s² = {s¹, V} + (i/2)Δ_q s¹ − (i/2)∂_p²f:∂_q²V, and its *source*
lies in K_orbit (f's derivatives are constant, those of g polynomial in t). s² itself may live on a further cover;
its trace Tr(s²)/n is a primitive in K_orbit, so each character component of the source is exact in K_orbit. The component odd in r1 and in r12 is

    D s²_mix = {s¹₁, V₁₂} + {s¹₁₂, V₁}        on  E_orbit: y² = Q₁(t)Q₁₂(t),  genus 1

(the quantum terms and {g, V} carry a single radical character each; the separation uses the radicals, not the
couplings, so it holds at fixed numerical couplings and with Z₂ ≠ 0). Hence all periods and residues of the mixed
source on E_orbit vanish; a primitive on a cover cannot evade this.

Step 2 (the period is a bracket). Let c be a cycle around the two roots of Q₁ (W₁₂ is single valued on it). Then

    ∮_c ({s¹₁, V₁₂} + {s¹₁₂, V₁}) dt = {f, I_c} = u·∂_{q1}I_c + w·∂_{q2}I_c,     w := ∂f/∂p2|_L,
    I_c = ∮_c {W₁₂, V₁} dt = (Z₁λ/|v|²) ∮_c [ (q1×v)·(q×v) r12/(|q×v|² r1³) − (q1×v)·ℓ1/(|ℓ1|² r1 r12) ] dt.

Indeed {{f, W₁₂}, V₁} = {f, {W₁₂, V₁}} − {W₁₂, {f, V₁}} (Jacobi) and
{{f, W₁}, V₁₂} − {W₁₂, {f, V₁}} = {s¹₁, DW₁₂} − {W₁₂, Ds¹₁} = D{s¹₁, W₁₂}, a single-valued function on c; f is
D-invariant, so ∮{f, ·} = {f, ∮ ·}; I_c is rotation invariant, so {f, I_c} sees only ∂_pf|_L. (Second form of I_c:
∂_{p1}W₁₂ = −(v/|v|²)W₁₂ + λ r12 v×(q×v)/(|v|²|q×v|²), then one integration by parts.) Only first derivatives
of f enter; I_c does not depend on f. Checked for fifteen f with non-trivial Hessians to 10⁻¹⁴ (`periods.py` 1);
Codex found the same structure independently (source = D[Hess f(a, b)] + ∂_pf·C/y, `codex/INDEPENDENT_1.md` (1)–(3)).

Step 3 (the kicks span). 𝒦 := ∂_qI_c ∈ ℂ⁶ satisfies 𝒦·p = D I_c = 0. Claim: for generic (p, L) ∈ M_E × ℂ³ the
vectors 𝒦(q, p), q in the leaf {L(q, p) = L}, span p^⊥. Certified by ball arithmetic (`certify.py`: rigorous
enclosures of the periods with `acb.integral`; a 5×5 determinant of the kicks of five orbits of one leaf excludes
0) at a rational p with E ≠ 0 and at a null p (E = 0); independently by Codex with exact rational arithmetic
(exactness of the differential ⇔ a polynomial identity 2PF′ − P′F = 2P ∂_pf·C with deg F ≤ 2, P = Q₁Q₁₂; rank 5,
kernel span{(p1, p2)}; `codex/exactness.py`). A third, independent certificate encloses the period functional
of the theorem itself (not ∂_q of the closed form of I_c): `audit/a6_ball.py`, own code, at both points of
`certify.py` (its enclosures contain the values there) and at two further points (E ≠ 0 and null p). What the proof
needs from a witness: (i) the determinant is ≠ 0 on an open neighbourhood U of the witness (continuity); (ii) the
finitely many algebraic s⁰, s¹, s², ρ^j continue along a path in the irreducible shell from their base point into U,
and the graded identities continue with them; (iii) d_pf = 0 on an open set gives d_pf = 0 for that branch. One
witness per case suffices: E ≠ 0 by the scaling 𝒦(q, μp) = μ⁻³𝒦(q, p) (which maps the shell E to μ²E); E = 0 is not
reached by scaling and has its own witnesses. (Codex's rational exactness matrices give, in addition, a Zariski-open
set without any choice of cycle.)
Hence (u, w) ∥ p at generic points: d_pf = 0 on M_E, f = F(L) on the shell, F algebraic and homogeneous.

Step 4. s − 𝔉[F] − k∘h is a Class II symmetry of top degree ≤ d − 1; repeat. Degrees are not bounded below (e.g.
1/L_z), so the result is a completed formal sum, not a finite one. ∎

* **Why λ = 0 is different.** For two nuclei I_c = ∮{W₂, V₁} dt ≡ 0: W₂ depends on (q2, p2), V₁ on q1. The curve
  y² = Q₁Q₂ still has genus 1; the genus alone obstructs nothing (Codex: the source is D[Hess f(a, c)], exact).
* The mixed differential also has residues at infinity (Codex, `codex/residues.py`): s² needs logarithms as well
  as elliptic integrals. The second cycle gives further non-zero periods (`periods.py` 2); not needed.
* T, f = F(L), and f = k(T − E) give zero, as they must (`periods.py` 1).
* Not done: a classification of Class II symmetries when one coupling is off; second-order conditions in the
  single-character sectors (Z₁², ħZ₁), which are residue conditions on genus-0 curves and cannot rescue anything.

## 4. Corollary: no intertwiners between different parameter values

**Corollary.** Let D be a differential operator with coefficients in 𝔽₆ (or a Class II formal symbol), R an operator
(symbol) of the same calculus, with H_{E′,Z′,λ′} D = R H_{E,Z,λ} and D ∉ {A H_{E,Z,λ}}. Then
(E′, Z₁′, Z₂′, λ′) = (E, Z₁, Z₂, λ); no hypothesis on the couplings, active or not. (So for Z₁λ ≠ 0: D = AH + P(L̂)
by [SF].) Pullbacks by maps of ℝ⁶ are not in the class and do relate parameter values: the dilation
U_μψ(q) = ψ(μq), H_{μ²E, μZ, μλ} U_μ = μ² U_μ H_{E,Z,λ}; electron exchange (Z₁ ↔ Z₂); rotations and parity (same
parameters).

*Proof.* Top degree: (T − E′)d⁰ = ρ⁰(T − E). If E′ ≠ E, d⁰ vanishes on the shell: reduce and repeat, D ∈ {AH}. If
E′ = E: ρ⁰ = d⁰ and, on the shell, D d⁰ = −i(V′ − V)d⁰, d⁰ ≢ 0 on a generic orbit. There d⁰ ∈ K_orbit (or algebraic
over it: on a cover the residues of dlog are integers, and descend divided by ramification indices), so
dlog d⁰ = −i(V′ − V)dt has rational residues at every place. Over t = ∞ they are
i Σ_j ±δ_j/√a_j (δ = Z₁′ − Z₁, Z₂′ − Z₂, λ − λ′), all sign choices: each 2δ_j/√a_j ∈ iℚ for generic p on M_E,
so δ_j = 0. ∎

The last line is the content (auditor, `audit/AUDIT.md` F8, `audit/a5_controls.py`): for one electron in ℝ³ the
only a_j is p² = 2E, constant on the shell, the argument gives only 2(Z′ − Z)/√(2E) ∈ iℚ, and this is attained:
with E = −κ²/2, D = q·∇ − κr + Z/κ + 1 satisfies H_{Z+κ}D = RH_Z (so(2,1) ladder), D ∉ {AH}. In ℝ⁶ each of a, b,
|v|² varies on M_E.

## 5. S sector: Theorem 3 (nothing maps S states anywhere else)

**Setting: the quotient calculus of [SF §3], with algebraic symbols.** S states are functions ψ(r), r = (r1, r2, r12).
C := {L(q, p) = 0} ≅ {(q, ξ)}, p = Σ_j ξ_j∇r_j (q not collinear); motion on C is planar, n̂ := π/|π| = ± the normal
of the triangle. An *operator along the quotient* takes functions of r to functions on ℝ⁶; its symbol σ(q, ξ) is a
function on C. A formal symbol is σ = σ⁰ + σ¹ + …, σ^j algebraic on C, homogeneous of degree d − j in q at fixed
Cartesian p, each a branch holomorphic at the generic point of C ∩ {T = E}. The two compositions are those of
[SF §3]: with h_S = T − E + V + T₁ the symbol of the S-wave operator H_S,

    sym(H∘S) = h_S σ − i p·∇_q|_ξ σ − ½Δ_q|_ξ σ   (exact: H is differential),    sym(R∘H_S) = Σ_γ ((−i)^{|γ|}/γ!) ∂_ξ^γρ ∂_r^γh_S.

σ is an *S-sector symmetry* if sym(H∘S) = sym(R∘H_S) for some formal ρ; σ ≡ σ′ if σ − σ′ = sym(A∘H_S). This is
"HSψ = RHψ on S states, whatever sector Sψ lies in"; it contains the intertwiners H_𝒮′D = RH_S of [SF] (rows
Σ_l Y′_l D_l). ▸ There is one ideal only (that of h_S), handled by regularity on C ∩ shell as in §1; no ideal of L
and no multipliers c_i appear. (The first version of this section worked on ℝ⁶ modulo the left ideal (h, L₁, L₂, L₃);
see the remark at the end.) Conventions: this is a left calculus in r; nothing below depends on the choice at the
orders used, because the leading symbol in step 3 has no ξ-dependence. Both compositions are bidifferential
operators with coefficients on C; the associativity H∘(A∘H_S) = (H∘A)∘H_S is an identity between such operators
which holds on all polynomial symbols (operators), hence on all symbols — so σ ≡ σ′ preserves symmetries.

Used from [SF §3]: D := p·∇_q|_ξ − ∂_rT·∂_ξ is the free flow on C; {x, V_j} := ∂_ξx·∂_rV_j = ∂_px·∂_qV_j is a
derivative of x along C (the directions (q1, 0), (0, q2), (q, −q) of δp preserve L = 0), so it is the ℝ⁶ bracket of
any extension; with c := ρ − σ the symbol identity is

    −iDσ + i{σ, V} + 𝓕(σ) + 𝓠_V(σ) = c∘h_S,                                                              (5.1)

𝓕 linear, V-independent, lowering the degree by ≥ 2 (the terms with T₁, ∂_r^γT, Δ_q|_ξ), 𝓠_V linear in V with at
least two ξ-derivatives of σ, lowering the degree by ≥ 3. The free operator commutes with the sign changes of the
radicals at fixed Cartesian p ([SF §3], "Characters"). **Orbitwise characters on C.** On a generic orbit in
C ∩ shell, K_orbit = ℂ(t)(√Q₁, √Q₂, √Q₁₂). Call x *of character χ* if on generic orbits of C (shell and nearby
shells) it lies in the χ-part of K_orbit. Then (Codex, `codex/REVIEW_3.md` §1, where 𝓕 and 𝓠_V are written out degree by degree): vector fields
that are rational in Cartesian coordinates on C preserve the character (they commute with the deck transformations
of the regular family of orbits) — not arbitrary derivatives along C: ∂_{r1} turns r1 into 1; each homogeneous piece
of 𝓕 preserves it (the free calculus is equivariant under r_j ↦ −r_j, ξ_j ↦ −ξ_j; equivalently its coefficients are
rational in the coordinates r1², r2², q1·q2); x ↦ {x, V_j} and the V_j-part of 𝓠_V multiply it by χ_j;
if x is algebraic and Dx has character χ on the shell, then on each orbit x = (the unique χ-primitive, if χ ≠ 1, or a
rational function, if χ = 1) + constant (trace, §1). **Representatives off the shell.** A character statement on
the shell says nothing about an arbitrary extension, and c is computed from the extension. Whenever a term y "has
characters in a set X" below, its representative is chosen so on neighbouring shells too: the components of y in
other characters vanish on the shell, are divisible by T − E with regular quotient, and are removed by subtracting
their full right composition A∘h_S (which changes lower terms only); then the corresponding c has characters in X.
Such an extension exists: on the shell the χ-component is √Q_χ·R(t; orbit) (√Q_χ the product of the radicals of
χ), R rational in t and algebraic in the orbit parameters; extend the dependence on the orbit parameters off the
shell in any algebraic way. An orbit constant counts as character 1.

**Theorem 3.** Let Z₁λ ≠ 0 and σ a formal S-sector symmetry (algebraic symbols on C as above). Then σ ≡ const.
In particular there is no S → P°, S → Pᵉ, S → D, … intertwiner with algebraic symbol.

*Proof.* **Step 1 (leading symbol f(p), degree 0).** If σ⁰ vanishes on C ∩ shell, subtract (σ⁰/(T − E))∘h_S and
lower the degree; so assume it does not. Degree d of (5.1): c⁰ = 0. Degree d − 1: Dσ⁰ = i c¹(T − E), so σ⁰ is
constant on shell orbits; extend it off the shell as an orbit invariant (subtracting an element of the ideal):
c¹ = 0. Degree d − 2, on the shell: Dσ¹ = {σ⁰, V} − i𝓕(σ⁰). On a generic orbit 𝓕(σ⁰) is rational in t and
{σ⁰, V_j} = (Z_j/2){σ⁰, Q_j}/Q_j^{3/2}, so the residues of the source at the places over t = ∞ are
r₀ + Σ_j ±(Z_j/2){σ⁰, a_j}/a_j^{3/2} with independent signs, and all vanish (σ¹ algebraic; ramification, §1):
{σ⁰, a} = {σ⁰, |v|²} = {σ⁰, T} = 0 on C ∩ shell. These three flows are the shears, they preserve C and span
{q : L(q, p) = 0}: σ⁰ = f(p) on C ∩ shell, f algebraic on M_E, and d = 0. (Any f occurs to this order, e.g. p1:
S → P°.) So a symmetry of degree < 0 is ≡ 0, and a symmetry is determined modulo the ideal by f.

**Step 2 (order Z₁λ, classical: f = F(n̂); no S → P°).** Take σ⁰ = f(p) (so Dσ⁰ = 0, c¹ = 0) and put
y := σ¹ − (s¹₁ + s¹₁₂)|_C with s¹_j = {f, W_j} of Theorem 1b; f is a function on M_E and every p occurs on C, so u, w are defined, and they satisfy
Ds¹_j = {f, V_j} identically on C. Then Dy has characters 1 and χ₂ only, hence so does y (representative chosen as above), and
c² (defined by i c²(T − E) = Dy − …) likewise. In the degree d − 3 equation the part odd in r1 and in r12 is therefore, exactly as
in Theorem 2, {s¹₁, V₁₂} + {s¹₁₂, V₁} restricted to C ({y, V_j}, 𝓕, 𝓠_V and c²V_j carry other characters), and
its period over c is u·∂_{q1}I_c + w·∂_{q2}I_c. On C the kicks 𝒦 = ∂_qI_c lie in the plane (I_c is invariant under
the reflection in the plane) and span the three in-plane directions tangent to the shell — certified at sample
points: `certify.py` B (E ≠ 0), `codex/review2_null_certificate.py` (E = 0), `audit/a6b_ball_planar.py`
(independent code, both), Codex's exact rational rank 3 with kernel span{(p1, p2), (n̂, 0), (0, n̂)}; genericity as
in Theorem 2 step 3. So the in-plane p-gradient of f is normal to the shell: f is constant on
{p1, p2 ∈ Π} ∩ M_E for every plane Π, i.e. f = F(n̂) on C ∩ shell. S → P° (f odd under parity) is excluded here.
▸ The classical obstruction cannot remove F(n̂): n̂ is an exact integral of the true flow on L = 0, for any central
forces.

**Step 3 (order ħZ₁λ: F is constant).** On C, F(n̂(p)) and F(n̂(q)) are the same function (n̂(q) := the normal of
the triangle, with the sign fixed by continuity). Take σ⁰ = F(n̂(q)): it has no ξ-dependence, and p·∇_qσ⁰ = 0
because ∇F is vertical and p horizontal on C. In (5.1) every term with ∂_ξσ⁰ drops, exactly and for any V
([SF §3]: "the potential does not occur"):

    degree −1:  c¹ = 0;        degree −2:  −iDσ¹ − ½Δ_qF(n̂(q)) = c²(T − E).

Let Ψ(a, b) := ∇²_SF(n̂)(n̂×a, n̂×b) (∇²_S the intrinsic Hessian on the sphere; Ψ is constant on a planar orbit and
is not seen by ∂_ξ), P := n̂·π, N := n̂·(q1×q2). Then Δ_qF(n̂(q)) = [Ψ(q1, q1) + Ψ(q2, q2)]/N² and, identically on C
(any T),

    κ  := −(i/2NP)[Ψ(p1, q1) + Ψ(p2, q2)],                      Dκ  = (i/2)Δ_qF,
    k₁  :=  (i/2P²) Ψ(p2, p2) B₁/(|ℓ1|² r1),                     Dk₁  = {κ, V₁},
    k₁₂ := −(i/2P²) Ψ(p1 + p2, p1 + p2) (q·v)/(|q×v|² r12),      Dk₁₂ = {κ, V₁₂}

(proved by rational cancellation with symbolic Ψ on C: Codex, `codex/review3_exact.py`; also `sector_quotient.py`
a, b: evaluation at rational points, 40 digits; the auditor, `audit/a4_sector.py`, for
arbitrary Ψ, and Codex, `codex/REVIEW_2.md` §5; for F = n̂_m, Ψ = −F·(scalar product) and κ = (i/2)(q·p)/(π·(q1×q2))F).
(i) σ¹ = κ + g with g constant on shell orbits, of degree −1; extend g as an orbit invariant, so c² = 0.
(ii) Degree −3 on the shell: Dσ² = {κ + g, V} − i𝓕(κ + g). Its r1-odd part is {κ, V₁} + {g, V₁}; since {κ, V₁} = Dk₁
with k₁ algebraic, the residue at infinity of {g, V₁}dt vanishes by itself: {g, a} = 0; likewise {g, |v|²} = 0. So
g is invariant under the three shears: a function of p, impossible in degree −1 unless g = 0 on the shell.
(iii) Put y := σ² − k₁ − k₁₂: Dy has characters 1 and χ₂ only, hence so do y (representative as above) and c³. (iv) Degree −4: the part odd
in r1 and in r12 of the source is exactly

    M_Ψ := {k₁, V₁₂} + {k₁₂, V₁}

({y, V_j}, the pieces of 𝓕 applied to σ² and to σ¹ = κ, 𝓠_V(κ), c³(V + T₁) and ∂_ξc³·∂_rT carry other characters;
the full degree −1 … −4 equations are displayed in `codex/REVIEW_3.md` §3), and σ³ algebraic forces ∮_c M_Ψ dt = 0 on every
generic planar shell orbit (trace, as in Theorem 2 step 1). (v) M_Ψ is linear in the three components of Ψ, which
are the same for all orbits with the same p. The 3×3 matrix of the periods of the three basis tensors over three
orbits with the same p has a determinant whose ball enclosure excludes 0, at a rational p with E ≠ 0 and at a null
p (`sector_quotient.py` c; a third time by the auditor at points of his own, `audit/a7_step3_det.py`); genericity
as in Theorem 2 step 3, with: the witnesses have n̂ = e_z and other normals follow by rotation covariance; E ≠ 0 by
scaling (M_Ψ dt is homogeneous of degree −5 in p in all three components); Ψ depends on n̂ only, so "three orbits
with the same p" is a convenience, not a requirement. Independently and without quadrature (Codex,
`codex/review3_exact.py`): M_Ψ dt = C(t)dt/(Q₁Q₁₂y) is exact iff 2P₄G′ − P₄′G = 2C has a solution G of degree ≤ 2
(P₄ = Q₁Q₁₂), and over exact (Gaussian) rationals this forces Ψ = 0 on each of three leaves at both witnesses
(rank 3; Zariski-open). Hence Ψ = 0: ∇²_SF = 0 on an open set of the sphere,
so ∇F is a parallel field on a surface of non-zero curvature, ∇F = 0, F is constant. Then σ − F is a symmetry of
degree < 0, hence ≡ 0 (step 1). ∎

So p1×p2/|p1×p2| (S → Pᵉ for free motion) does not extend. For F = n̂_m the statement is: the centrifugal term
ρ²/(2|q1×q2|²) that separates the Pᵉ equation from the S equation (H(n̂ψ) = n̂(H + ρ²/(2|q1×q2|²))ψ on S states)
cannot be gauged away by an algebraic symbol.

**Remark: the ℝ⁶ formulation and the period formula (not used in the proof).** On ℝ⁶ one can instead work modulo
the left ideal (h, L₁, L₂, L₃), in the class of branches holomorphic at the generic point of C ∩ {T = E} (needed:
with shell regularity alone 1/L₁ is admissible and the ideal contains 1; Codex, `codex/REVIEW_2.md` §1). That ideal
is proper (auditor, `audit/AUDIT.md` F2): at a generic point of C ∩ shell, T − E, L₁, L₂, L₃ have independent
differentials, so they form a regular sequence in the ring of germs and their syzygies are Koszul; the Koszul
syzygies lift to ⋆-identities with remainders in the ideal (L_i⋆h = h⋆L_i exactly; L_i⋆L_j − L_j⋆L_i = iε_ijkL_k);
hence the leading symbol of every element of the ideal lies in (T − E, L), the associated graded quotient is the
germs of functions on C ∩ shell, and 1 is not in the ideal. In that formulation ρ is defined modulo Σ e_i⋆L_i, and
with s⁰ = f(p), s¹ of Theorem 1b one gets c⁰ = c¹ = 0, c² = 0 (the equations hold identically off C and off the
shell), so that steps 1–2 read the same (auditor F3). The equivalence of the two formulations is not proved here
and not used. For step 3 the ℝ⁶ picture gives a formula rather than a proof: in Weyl calculus
b⋆L_i = bL_i + (i/2)X_ib + … (X_i = rotation about axis i), so a classical term g = Σ b_iL_i reduces to
−(i/2)Σ X_ib_i; applied, heuristically, to the monodromy {F(n̂), I_c} of the ambient classical series (which is
multivalued near C, hence outside the class — the gap found by the audit, F1) this predicts

    ∮_c M_Ψ dt = (i/2P²) Σ_{j,k} H_jk Φ(ε_j, ε_k),    H_jk := ∂²I_c/∂q_{j,n}∂q_{k,n},  Φ = ∇²_SF,  ε = (n̂×p2, −n̂×p1).

The formula is confirmed numerically (`sector.py` 3, 5: free control and F = n̂_m to 10⁻¹⁴; `sector_hessian.py`:
three F by finite differences; `codex/review2_checks.py`: F = n̂_xn̂_y to 3·10⁻¹⁶; `audit/a4_sector.py`: arbitrary Φ,
relative 10⁻¹⁶) and H is of rank 3 over orbits (`certify.py` B). It explains the mechanism — the order-ħ obstruction
is the normal–normal Hessian of the same elliptic period — but the proof above does not rest on it.

**Class I on the S sector.** ▸ The proposed mechanism was wrong: F(n̂) is *not* killed at the free degree −2
equation — κ is Class I (poles on q1×q2 = 0 and on π = 0 only), and F(π̂) is an exact symmetry of free motion. It is
killed at degree −3 (order ħZ₁), by a pole: by (ii) the r1-odd part of σ² is k₁, singular on the mixed divisor
ℓ1 = 0 of C (there |ℓ1|² vanishes to second order and B₁/r1 ≠ 0); regularity gives Ψ(p2, p2) = 0 for all p2, so F is
constant. This needs Z₁λ ≠ 0 as proved here: (ii) removes g with both shears; with λ = 0 the r1-odd source is
{κ + g, V₁} and the argument does not show that it is Dk₁ (Codex, `codex/REVIEW_3.md` §5). With Z₁ alone B1 also
leaves a larger set of leading symbols on C (functions of p and of the shear coordinate γ, e.g. ℓ1 = −γπ: L⃗1 maps
S → Pᵉ), which is not classified here. Consistent with the controls: for λ = 0, ℓ1/|ℓ1| (= ∓n̂ on C) is an exact
(classical) S → Pᵉ symmetry; it is regular at the generic point of C but has the mixed exceptional divisor ℓ1 = 0:
Class II, not Class I.

Other source sectors (P → D, …): not treated here; the frame of [SF §3] would be needed.

## 6. Answers to the conjectures

| | statement | verdict |
|---|---|---|
| (1) | Class I, Z₁λ ≠ 0: only functions of L⃗ mod H | true (Theorem 1c; also a special case of Theorem 2) |
| (1), sectors | F(n̂) killed in Class I | true, but at order ħZ₁ by a pole on ℓ1 = 0, not at the free equation (§5) |
| (2) | Class II, first order: every f(p, L) extends | true (Theorem 1b); B1 still restricts s⁰ to f(p, L) |
| (3) | Class II, second order: Z₁λ periods kill all f but F(L) | true (Theorem 2); the period is {f, I_c} |
| S → P | Class II in the quotient calculus (symbols on C, regular at the generic point of C ∩ shell) | exist at first order (any f(p)); P° removed at order Z₁λ; Pᵉ (F(n̂)) removed at order ħZ₁λ (Theorem 3) |
| corollary | no intertwiners between different (E, Z, λ) | true for all couplings, both classes (§4); pullbacks (dilation, exchange) are outside the class |

No surviving symbol was found. Codex's attempt to construct one gave none off L = 0 and F(T, n̂) on L = 0
classically (the same statement as step 2 of Theorem 3).

## 7. Against scattering theory (motivation only; statements checked in `../symmetry_literature` §C)

For real, Δ-compact pair potentials (local singularities allowed) with integrably decaying gradients
(∇v = O(|x|^{−1−μ}), μ > 0), asymptotic velocities exist (Dereziński–Gérard, *Scattering Theory of Classical and
Quantum N-Particle Systems*, 1997, Thm 6.6.1, read; first constructed in Dereziński, Rev. Math. Phys. 3 (1991) 1,
not opened): the strong limits of e^{itH}f(x/t)e^{−itH}, f ∈ C_∞(X) (continuous, vanishing at infinity), are
f(P^±) for a commuting vector P^± that commutes with H, and 1_{{0}}(P^±) = 1^{pp}(H) (Thm 6.6.1(iii)): the kernel
is the pure point subspace. (That Coulomb meets the hypotheses is our check; the book states the theorem for
t → +∞.) So these are symmetries of helium on the continuous
spectrum, vector operators (connecting S to P scattering states), vanishing on bound states. For the classical
flow the book's chapter 5 excludes singular potentials; with Coulomb collisions allowed, the asymptotic velocity is
a complete set of commuting first integrals on the free region (Féjoz–Knauf–Montgomery, Nonlinearity 34 (2021)
8017, Thm 1.12, arXiv version read). Classically, the
coupling expansion of an asymptotic momentum is the primitive ∫_t^∞ of the sources above along real orbits:
algebraic for one Coulomb centre (p∞, §2), with elliptic integrals and logarithms from order Z₁λ on. That the
quantum P^± have symbols given by these formal series is *not* shown here (it needs its own microlocal argument),
and a classical one-centre formula does not by itself give an all-orders algebraic Weyl symbol. Theorems 2 and 3
exclude algebraic symbols; they do not classify non-algebraic symmetries. Bounded operators on L² in general
(spectral projections, functions of H) are outside the scope.

## 8. Status

| statement | status |
|---|---|
| Framework on ℝ⁶: grading, regularity on the shell, left ideal, exact symmetries 𝔉[G] (Weyl symbols G(L)) | proved (written); formulas checked (`calculus.py`); co-signed by Codex |
| Source-versus-primitive: sources in K_orbit, primitives handled by trace / ramification | proved (written, §1; Codex `REVIEW_2.md` §3) |
| Theorem 1a (B1, Class II), 1b (first-order extension) | proved (written); identities checked at 40 digits at random rational points; co-signed with corrections (applied) |
| Theorem 1c (Class I, ℝ⁶): f = F(L) locally, F algebraic | proved, given the divisor argument of [SF §2 B2] (irreducibility and dominance of the divisor read, not redone); the Class I properties (R), (χ) filled in by the auditor (§2); no polynomiality, no terminating induction |
| Theorem 2 step 2 (period = {f, I_c}) | proved (written, Jacobi identity); verified numerically to 10⁻¹⁴ at sample points; independent derivation by Codex |
| Theorem 2 step 3 (kicks span p^⊥) | **certified at sample points, not proved by hand**, three ways: (i) ball arithmetic on ∂_q of the closed form of I_c, one rational p with E ≠ 0 and one null p (`certify.py`); (ii) Codex's exact rational exactness test at a further point with E ≠ 0; (iii) the auditor's ball certificate of the period functional itself, independent code, at the points of (i) and two more (`audit/a6_ball.py`). Remaining trust: python-flint, sympy differentiation |
| Theorem 2 (ℝ⁶, Class II, Z₁λ ≠ 0) | proved, with that one computer-assisted step; co-signed by Codex; holds per the independent audit (steps 1, 2, 4 re-derived, step 3 re-certified) |
| Corollary (§4) | proved (written); co-signed with corrections (applied; the "only relation" sentence was false and is deleted) |
| §5 framework: quotient calculus on C (operators along the quotient, one ideal) | definitions and the composition formulas are those of [SF §3], extended to algebraic symbols (the H∘S formula is exact because H is differential). The earlier ℝ⁶ formulation modulo (h, L) is kept as a remark: properness of that ideal proved (regular sequence, Koszul; auditor F2); equivalence of the two formulations not proved and not used |
| Theorem 3 step 1 (leading symbol f(p), degree 0) | proved (written, §5); the character facts for the free quotient calculus are proved in `codex/REVIEW_3.md` §1 (equivariance), in corrected form |
| Theorem 3 step 2 (f = F(n̂); no S → P°) | proved with a computer-assisted rank: 3×3 determinants certified by balls at sample points, E ≠ 0 (`certify.py` B) and E = 0 (`codex/review2_null_certificate.py`), independently `audit/a6b_ball_planar.py` (own code, both cases), and Codex's exact rational rank 3 |
| Theorem 3 step 3 (F constant; no S → Pᵉ, D, …) | **rewritten after the audit (finding F1), closed rather than demoted**, in the quotient calculus; no reduction rule and no Hessian formula is used. Closed forms κ, k₁, k₁₂: proved by rational cancellation with symbolic Ψ (Codex, `codex/review3_exact.py`), also evaluated at rational points (`sector_quotient.py`) and checked by the auditor for arbitrary Φ; Δ_qF(n̂(q)) formula: derived by Codex, checked by the auditor (10⁻³⁰). Obstruction: (i) ball certificate of the 3×3 period matrix of M_Ψ at sample points, E ≠ 0 and E = 0 (`sector_quotient.py` c; rerun by Codex); (ii) Codex's exact rational exactness test with symbolic Ψ, rank 3 at both witnesses. Proved with a computer-assisted rank, co-signed by Codex with corrections (applied: character lemma restricted, off-shell representatives, Class I needs Z₁λ ≠ 0). Independently audited in this form: `audit/AUDIT_2.md` (F1 closed; degree −4 accounting and character lemma re-derived; determinant reproduced and re-certified with own code at own points, `audit/a7_step3_det.py`; five wording fixes G1–G5, applied) |
| The ℝ⁶ reduction rule and the Hessian formula for ∮ (remark in §5) | not part of the proof any more; heuristic derivation, numerically confirmed (free control; three F by finite differences; arbitrary Φ by the auditor to 10⁻¹⁶; Codex's quadratic harmonic) |
| Class I on the S sector (pole at degree −3; F(n̂) candidates) | follows for Z₁λ ≠ 0 from Theorem 3 step 3 (ii) and uniqueness in the character χ₁; the earlier claim "with Z₁ alone" is withdrawn (not established) |
| Hydrogen control; two-nuclei control | verified, classical statements (`calculus.py` 5; I_c ≡ 0 structurally; Codex: exact primitive; auditor: two further separable controls give zero periods with non-zero sources) |
| §7 | motivation; existence of P^± and its kernel checked against Dereziński–Gérard Thm 6.6.1 (`../symmetry_literature`); the rest qualified |
| Other sectors; decoupled Class II classifications; hand proof of Theorem 2 step 3; non-algebraic (elliptic) symbol classes | open |

Not machine-checked. Collaboration record and Codex's position: `COLLAB.md`, `codex/`. Independent audit:
`audit/AUDIT.md` (no statement found false; findings F1–F11 all applied; F1 by rewriting Theorem 3 step 3, not by
demoting it) and the follow-up `audit/AUDIT_2.md` (Theorem 3 confirmed at the standard of Theorem 2; G1–G5 applied).

Files (`~/.venvs/sao/bin/python`): `calculus.py` → `out_calculus.txt`; `periods.py` → `out_periods.txt` (identity,
candidates, ranks, quadrature checks); `certify.py` → `out_certify.txt` (python-flint balls); `sector_quotient.py` → `out_sector_quotient.txt` (Theorem 3 step 3); `sector.py`, `sector_hessian.py` →
`out_sector.txt`, `out_sector_hessian.txt` (the ℝ⁶ reduction-rule remark); `figure_data.py` → `out_figure_data.json`; `figure.py` (`~/.venvs/r4/bin/python`) →
`symmetry_pseudo.png`; Codex: `codex/INDEPENDENT_1.md`, `codex/REVIEW_2.md`, `codex/exactness.py`,
`codex/review2_checks.py`, `codex/review2_null_certificate.py` and their outputs.
