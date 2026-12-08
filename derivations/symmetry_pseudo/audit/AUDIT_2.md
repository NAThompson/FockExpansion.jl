# Follow-up audit: the rewritten Theorem 3 (README §5)

2026-12-07. Same auditor as `AUDIT.md`. Scope: only the rewritten §5 (quotient calculus), its status rows, and a
glance at F2–F11. Read: README §5/§8, `sector_quotient.py`, `codex/REVIEW_3.md`, `codex/review3_exact.py` and
outputs. Own code: `a7_step3_det.py` → `out_a7_step3_det.txt` (imports only `core.py`). Nothing outside `audit/`
edited. **re-derived** = I redid it; **read** = read, no error found, not redone.

## Verdict

**Theorem 3 now deserves the word theorem.** F1 is closed. Standard: the same as Theorem 2 —
*hand-proved (written) except for rank statements that are computer-assisted at sample points* (step 2: in-plane
kicks of rank 3; step 3: a 3×3 period matrix nonsingular), each certified twice by independent means (ball
arithmetic and Codex's exact rational exactness test) at E ≠ 0 and E = 0, and now a third time by my own ball
certificate at points of my own. The closed forms κ, k₁, k₁₂ are exact identities (symbolic, Codex; I had checked
them for arbitrary Φ to 3·10⁻²⁹ in `a4`). No statement found false. Remaining findings are wording-level (G1–G5).

| item asked | result |
|---|---|
| (1) formulation well posed; is it "no S-sector symmetry"? | yes and yes (G1 one sentence missing). The equivalence with ℝ⁶ mod (h, L) does not matter for the verdict line as now worded |
| (2) degree −4 accounting | complete (re-derived, term by term) |
| (3) character lemma, restricted form | correct and sufficient (re-derived) |
| (4) reduction to F(n̂(q)) before step 3 | justified by steps 1–2 |
| (5) 3×3 determinant | reproduced at the README's witnesses (12 digits); non-zero, with ball enclosures, at two points of my own |
| F2–F11 | all applied as specified |

## (1) Formulation

Re-derived: for S = a(q)∂_r^α on functions of r, H(a ∂^αψ) = a·H_S∂^αψ − ∇a·∇(∂^αψ) − ½(Δa)∂^αψ gives exactly
sym(H∘S) = h_Sσ − i p·∇_q|_ξσ − ½Δ_q|_ξσ (H_S∘∂^α has symbol h_S(iξ)^α because ∂^α has constant coefficients;
∇a·∇ = Σ_j(∇a·∇r_j)∂_{r_j} has symbol i p·∇_qa). Both compositions are finite-order bidifferential in σ at each
degree, so they *define* the calculus for algebraic σ. Grading: scaling q at fixed Cartesian p preserves C; ξ has
degree 0, ∂_r lowers by one, h_S = (T − E) + (V + T₁) has degrees 0, −1. Subtracting the two formulas with
ρ = σ + c gives (5.1) with the stated signs; |γ| = 1 with T combines into D, with V into i{σ, V}, with T₁ into 𝓕.

Is this the theorem a reader expects? Yes — more so than the first version. "An operator that takes S states to
anything and intertwines H with H_S" *is* an operator along the quotient; this is the setting of [SF §3], it
contains all intertwiners H_𝒮′D = RH_S, and there is one ideal with no L-multipliers to get wrong. The ℝ⁶
formulation modulo (h, L) is a second model of the same question; since the Verdict line says "in the quotient
calculus of `../symmetry_full` §3", its unproved equivalence costs nothing. (What is *not* claimed, correctly: that
every ℝ⁶ algebraic symbol has a well-defined restriction to a quotient symbol beyond leading order.)

## (2) Degree −4 accounting (re-derived)

With d = 0, σ⁰ = F(n̂(q)), c⁰ = c¹ = 0, the graded pieces of (5.1) are those displayed in `REVIEW_3.md` §3; I
rederived all four, including the right-hand sides (c∘h_S)_{−3} = c³h₀ + c²h₁ − i∂_ξc²·∂_rT and
(c∘h_S)_{−4} = c⁴h₀ + c³h₁ − i∂_ξc³·∂_rT − i∂_ξc²·∂_rh₁ − ½∂_ξ²c²:∂_r²T. Every term, with its characters after
the normalisations of the proof (c² = 0; σ¹ = κ; σ² = k₁ + k₁₂ + y, y and c³ with characters in {1, χ₂}):

| term at degree −4 | characters | mixed χ₁χ₁₂? |
|---|---|---|
| i{k₁, V₁₂} + i{k₁₂, V₁} | χ₁χ₁₂ | **yes — this is i·M_Ψ** |
| i{k₁, V₁}, i{k₁₂, V₁₂} | 1 | no |
| i{k₁, V₂}, i{k₁₂, V₂} | χ₁χ₂, χ₁₂χ₂ | no |
| i{y, V_j} | χ_j, χ₂χ_j | no |
| 𝓕₂σ² | χ₁, χ₁₂, 1, χ₂ | no |
| 𝓕₃κ | 1 | no |
| 𝓠₃κ (= −½∂_ξ²κ:∂_r²V) | χ_j | no |
| 𝓕₄σ⁰, 𝓠₄σ⁰, 𝓠₃σ⁰ | 0 (σ⁰ has no ξ-dependence) | — |
| c³(V + T₁), −i∂_ξc³·∂_rT | {1, χ₂}·{1, χ_j} | no |
| c² terms; c⁴h₀ | 0; 0 on the shell | — |

Multiplier freedom: only c = ρ − σ exists in this calculus, and all its pieces are in the table. Gauge σ ↦ σ +
A∘h_S: used up by the normalisations (each changes lower terms only). Homogeneous additions: degree −1 (g) is
killed in (ii) — the argument is right: the χ₁ source at degree −3 is {κ, V₁} + {g, V₁}, 𝓕₂(κ + g) is of trivial
character, {κ, V₁} = Dk₁ is exact, so the χ₁ residue at infinity is that of {g, V₁} alone; with χ₁₂ likewise and
Dg = 0, g is shear invariant, a function of p, of degree −1, hence 0 on the shell. Degree −2: an orbit constant
inside y, harmless ({·, V_j} gives single characters). Degree −3: sits on the left-hand side. So
Dσ³|_{χ₁χ₁₂} = M_Ψ exactly, and the trace argument applies because every term of the source lies in K_orbit.

## (3) Character lemma

The restricted form is what is true, and it is enough. Re-derived: in the squared coordinates (r1², r2², q1·q2)
and their momenta, T, T₁ and all contractions ∂_ξ^γ ⊗ ∂_r^γ have rational coefficients, and those coordinates are
rational functions on C in Cartesian (q, p) (ξ_j = r_j × rational, so ξ_j/r_j and T₁ are rational); so each 𝓕_m is
a differential operator on C with rational coefficients and commutes with continuation in t along the regular
family of orbits. {x, V₁} = (Z₁/r1³) q1·∂_{p1}x and ∂_{ξ1}^m x ∂_{r1}^m V₁ ∝ r1^{−2m−1}(q1·∂_{p1})^m x multiply by
χ₁. The necessary hypothesis — x has its character on a neighbourhood of orbits in C, not only on the shell,
because q1·∂_{p1} is transverse to the shell — is stated ("shell and nearby shells") and secured by the paragraph
"Representatives off the shell".

## (4) Reduction to F(n̂(q))

Justified. Step 1 gives every reduced leading symbol as f(p) of degree 0 (re-derived: D²{σ⁰, Q_j} = 2{σ⁰, a_j},
D³ = 0 hold on C because Q_j, B_j, a_j are rotation invariant; residues at the eight places; shears span the
fibre). Step 2 gives f = F(n̂) on C ∩ shell (accounting re-derived: Dy and c² have characters {1, χ₂}; 𝓠₃f single
characters). F(n̂(p)) = F(n̂(q)) on all of C, so σ⁰ − F(n̂(q)) vanishes on C ∩ shell and is removed by an element of
the ideal. Any symmetry not ≡ 0 therefore has a representative starting with F(n̂(q)), F a local branch.

## (5) The determinant, with my own code

`a7_step3_det.py`: M_Ψ = {k₁, V₁₂} + {k₁₂, V₁} from the closed forms with `core.py`'s chain rule; 30-digit
quadrature and `acb.integral`.

| point | det of the 3×3 period matrix |
|---|---|
| README witness, E ≠ 0 | 26.66953159022 + 213.8148040158 i (README: −26.6695315902 − 213.814804016 i) |
| README witness, E = 0 | 11.12532253178 − 55.7087640067 i (README: the same) |
| mine, p1 = (3/4, −2/5), p2 = (1/3, 5/7), three other orbits | [−6304.355313 ± 4·10⁻⁷] + [1122.245752 ± 5·10⁻⁷] i — excludes 0 |
| mine, null p1 = (3, 4), p2 = i(25/13, 60/13) | [1.731062·10⁻⁹ ± 2·10⁻¹⁶] + [−5.90389·10⁻¹⁰ ± 2·10⁻¹⁶] i — excludes 0 |

The overall sign depends on the orientation of the cycle and the branch of r12 per orbit (an odd number of row
sign changes); only non-vanishing matters. Codex's exact test (rank 3 per leaf, no quadrature): read, not rerun.

## Remaining findings (all wording; none changes a statement)

**G1 — §5 Setting.** The ideal is used as an ideal: σ ≡ σ′ must preserve symmetries, i.e.
sym(H∘(A∘H_S)) = sym((H∘A)∘H_S) for algebraic A. True, but not said. *Fix, one sentence:* "both compositions are
bidifferential operators with coefficients on C; the associativity H∘(A∘B) = (H∘A)∘B is an identity between
such operators which holds on all polynomial symbols (operators), hence on all symbols."

**G2 — "Representatives off the shell".** Say why an extension with the prescribed characters exists: on the
shell the component is √Q_χ·R(t; orbit) with R rational in t and algebraic in the orbit parameters; extend the
dependence on the orbit parameters off the shell in any algebraic way. Also say once that an orbit constant
counts as character 1.

**G3 — step 2, "these use only derivatives of f along C".** At fixed q the direction δp1 ∝ p1, which occurs in
s¹₁ through u·p1, is *not* tangent to C. The statement is right only for derivatives in (q, p) jointly, or
simply because f is a function on M_E (every p occurs on C). *Fix:* "f is a function on M_E, so u, w are defined".

**G4 — step 3 (v), genericity.** Add: the witnesses have n̂ = e_z; other normals follow by rotation covariance;
E ≠ 0 by scaling (M_Ψ dt is homogeneous of degree −5 in p for all three components); Ψ depends on n̂ only, so
"three orbits with the same p" is a convenience, not a requirement.

**G5 — status.** Verdict and §8 say "not yet by an independent auditor" / "Not seen by the independent auditor in
this form"; this file is that check. §8 last paragraph: "findings F1–F11 all applied" — confirmed: F2, F3 (remark
in §5), F4 ("classically", hydrogen, status row), F5 (d ∈ ℚ; "What a symmetry is"), F6 (witness argument
(i)–(iii)), F7 (third certificate cited), F8 (remark after §4), F9 (fill-in in §2), F10 (convention sentence in
§5), F11 (`certify.py` comment corrected).

## Not done

Codex's `review3_exact.py` and the symbolic identities were read, not rerun (my `a4` had verified the same
identities numerically for arbitrary Φ). The Class I sector paragraph (now restricted to Z₁λ ≠ 0) was read only.
