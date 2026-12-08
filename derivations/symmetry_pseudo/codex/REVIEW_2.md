# TASK_2 adversarial review

2026-12-07. Scope: the current parent README, calculus.py, periods.py,
certify.py, sector.py and all four out_*.txt files; comparison with [SF] §2
B2 and with my TASK_1 derivation. No parent proof or script was edited.

**Overall verdict: co-sign with corrections for the full-space theorem and
parameter corollary; dissent from the S-sector framework as literally defined.
After the necessary sector-regularity repair, I co-sign the S-sector obstruction
with the clarifications below.** In particular the disputed spherical Hessian
formula is correct, including its sign. It holds for general F, not just n_m.
I give an independent derivation and a quadratic-harmonic transport check below.
The E=0 S-sector rank certificates missing from the supplied computations are
now supplied here. The global no-algebraic-symbol result survives this review.

## 1. Required framework repair: the S-sector ideal

The shell condition in §1 does **not** suffice for §5. Both classes allow
1/L_1: it is algebraic, homogeneous of degree -1 in q, and regular at the
generic point of T=E. It even has the required separated Class I form.
In the stated formal calculus it has a star inverse for L_1, obtained by
the usual recursive division starting with 1/L_1; all subsequent coefficients
remain algebraic and shell-regular. Consequently

    1 = a ⋆ L_1

in that algebra. Thus the left ideal (h,L_1,L_2,L_3) is the entire algebra.
Every symbol satisfies the stated S-sector symmetry condition, and every
symbol is equivalent to zero (and to every constant). This is precisely the
problem that the parent correctly repairs for h by requiring shell regularity.
Here it reappears for L. The formal quotient does not describe action on S
states if coefficients can be singular identically on their characteristic set.

**Required repair:** for the sector problem, specify an algebra of branches
holomorphic near the generic smooth point of C∩{T=E}, and use ideal multipliers
from that same algebra. Require the requisite jets near C as well, so that
the restriction, division by the regular constraint sequence, and star products
are defined. This excludes ramified branches such as sqrt(L_1) there, as well
as poles 1/L_1. Work locally away from π²=0, collisions and singular points of
the constraint map. Class I must inherit this extra sector condition.
All the sector verdicts below are conditional on this repair. Without it,
the literal theorem is vacuous and its operator interpretation is unjustified.

## 2. Itemized verdicts

| Requested item | Verdict | Reason / correction |
|---|---|---|
| Theorem 1(a) | Co-sign with corrections | The residue proof works on arbitrary finite covers. Replace the blanket K_orbit membership assertion by the source/trace statement in §3 below. |
| Theorem 1(b) | Co-sign | The explicit primitives and quantum free-flow primitive solve the off-shell first transport equation. |
| Theorem 1(c) | Co-sign with corrections | B2's divisor argument applies to algebraic branches using (R),(χ); its polynomial conclusion and terminating induction do not apply verbatim. See §4. |
| Theorem 2, step 1 | Co-sign with corrections | Trace a primitive down; normalize s¹ modulo h first. The source, not an arbitrary algebraic primitive, is in K_orbit. |
| Theorem 2, step 2 | Co-sign | Jacobi/integration by parts gives the stated first-derivative bracket; agrees with TASK_1. |
| Theorem 2, step 3 | Co-sign with corrections | Rank witnesses are sufficient, including the supplied null-shell witness. Ball-period analyticity gives generic analytic rank, whereas the rational cohomology certificate gives a Zariski-open statement. Distinguish these. |
| Theorem 2, step 4 | Co-sign | Weyl G(L) really commutes to all orders; conversion to the initial symbol convention is required. The conclusion is a completed formal sum. |
| Corollary §4 | Co-sign with corrections | Parameter equality holds even with inactive couplings and in Class II. Delete the claim that dilation gives the only relation outside the class. |
| Theorem 3, step 1 | Dissent as defined; co-sign with corrections after §1 repair | State nonzero *reduced* leading symbol, degree zero, and formal recursive uniqueness rather than an arbitrary representative having degree zero. |
| Theorem 3, step 2 | Co-sign after repair | Rank 3 and planar classical survivors are correct. Additional E=0 certificate supplied in this review. |
| Theorem 3, step 3 | Co-sign with corrections after repair | General Hessian identity proved in §5, quadratic harmonic checked independently. State the reduction/gauge and exclusion of homogeneous additions explicitly. |
| Class I S-sector paragraph | Co-sign with corrections after repair | Correct pole coefficient, including sign; the argument concerns the F(n) candidates. With Z₁ alone it is not a classification of all sector symmetries. |

## 3. Framework marks ▸ and full-space transport

**Shell regularity: co-sign.** The recursive division by T-E is valid for
holomorphic branches at a generic shell point, including the smooth part of
the null cone when E=0. Algebraic here must mean a locally chosen holomorphic
branch, not a ramified function at that point. The multipliers in the ideal
must obey the same regularity. The homogeneous formal grading makes the
recursion meaningful; no convergence is asserted.

**Replacing Step A by orbitwise characters: co-sign with correction.** An
arbitrary algebraic s^j need not lie in
C(t)(sqrt(Q₁),sqrt(Q₂),sqrt(Q₁₂)). The literal claim that every function below
lies there is false; there may be further algebraic covers. The valid statement
is: after first-order normalization the relevant *sources* lie in that field,
with coefficients in the algebraically closed field of orbit constants.
Their algebraic primitives can be traced into it. At first order F(p,M)
and its derivatives restrict to constants or polynomials in t: M is constant
on the orbit, and differentiating M introduces only affine q(t). Thus the
source has exactly the required character decomposition even though the
original primitive need not. No fixed-p Galois action on all Class II symbols
is being assumed.

For completeness, if dS=ω in a finite extension of this function field,

    d(Tr(S)/[extension degree]) = ω.

Separability is automatic in characteristic zero. Alternatively a nonzero
residue pulls back to its ramification index times that residue. These arguments
justify Theorem 1(a) at every infinity place, and Theorem 2 step 1 for both
residues and closed-cycle periods. A primitive on a cover cannot evade either
obstruction. Constants of integration, including algebraic functions of orbit
invariants, contribute no missing joint-odd character.

In Theorem 1(b), D commutes with Δ_q, so Δ_q f is D-invariant and
D[(Δ_q f)B₁/a]=Δ_q f. With f(p,L) extended off shell, m=0; its explicit
s¹ solves the first equation off shell. An arbitrary first solution differs
on shell by g(p,M), and the shell-vanishing difference can be removed by k¹∘h.
This is the normalization needed in Theorem 2 step 1, not an assumption that
every original representative already solves off shell.

The mixed component is unaffected by {g,V} and by the quantum terms: each
contains at most a single Coulomb radical character. Momentum derivatives of
an algebraic invariant g are polynomial in the orbit parameter with constant
algebraic coefficients. This remains true when couplings are fixed complex
numbers rather than independent formal parameters. The separation uses radical
characters, not differentiation with respect to couplings. A nonzero Z₂ adds
other characters and does not alter the χ₁χ₁₂ equation.

**Algebraic versus local analytic: co-sign with qualification.** The local
transport equations have analytic primitives by choosing a transversal, on a
regular generic flow box. This is a formal local statement, not a globally
analytic symbol or a convergent operator construction.

**Unbounded-below degrees: co-sign.** Negative homogeneous degrees are allowed,
e.g. 1/L_z in full space. The remainder argument therefore produces a formal
sum and cannot be replaced by a finite terminating induction.

Theorem 2 step 3 is sound: use one nonvanishing minor of a finite family of
leafwise kicks. Locally transport the cycles by Gauss–Manin continuation;
their period functions are analytic off the discriminant. A nonzero analytic
minor cannot vanish on an open subset of a connected regular parameter family.
The rational exactness matrices from TASK_1 give the stronger Zariski-open
formulation without choosing cycles. The shell quadric is irreducible for
every E, including the smooth dense locus of E=0, and q↦L has generic rank 3.
Scaling p by μ≠0 identifies every nonzero energy shell with the witness shell;
the scalar factor in the period/kick is nonzero. It cannot reach E=0: the
separate null witness in certify.py is essential. The exact rational rank
calculation was rerun here; ranks remain 5 and 3 with the reported minors.

**Weyl exact symmetries: co-sign.** For G(L), repeated p derivatives are
G's symmetric derivative tensors contracted with frozen rotation fields in q.
For every frozen axis τ, each pairwise scalar product of
q_a+θτ×q_a is even in θ. Hence all odd V contractions vanish; polarization
removes every odd Moyal term. For T, quadraticity truncates the commutator
to its vanishing Poisson bracket. This proof works for arbitrary locally
holomorphic algebraic G, not merely polynomials. Convert the Weyl symbol to
the initial left-symbol convention termwise; those conversion corrections
have lower q degree and remain algebraic. This proves the sufficiency used
in step 4. It does not identify G(L) with the ordinary functional calculus
G(L̂), whose components do not commute; use 𝔉[G] as the precise definition.

## 4. Class I and the corollary

**(R),(χ): co-sign with clarification.** A finite algebraic b(p,L) has a finite
discriminant/pole locus B(p,L); a finite collection of a_i(q) has a q-only
exceptional locus G. Include branch loci as well as poles. Away from them
every branch is holomorphic. Clear the finitely many (T-E) denominators and
use shell-regularity to remove their principal parts before restricting.
This introduces no new mixed exceptional divisor. Character components
remain finite sums of the same kind. Their independence can be checked on
a generic orbit: b_i are constant there, while the distinct radial branch
divisors have independent valuations. The other radicals in 𝔽₆, if present,
are handled in exactly the same orbitwise field with their own branch divisors.
This is a justification of the stated character operation on Class I, not
an action on unrestricted algebraic symbols at fixed p.

For B2, choose the rational section q=σ(p,L); the algebraic f obtained by
restriction has exceptional set in (p,L) only. The mixed divisor ℓ₁²=0 dominates
both q and (p,L), so is not contained in G=0 or B=0. Thus both null directions
of ℓ₁ in p₁-perp force p₁×u=0 just as in [SF]. The pair divisor forces
v×ω=0; the generated so(6) acts transitively on the smooth shell. This
differential argument applies to algebraic branches, giving f=F(L) locally.
What does **not** apply verbatim is [SF]'s polynomial-section conclusion
that F is polynomial, or its terminating degree induction. Those use the
differential-operator hypothesis absent here.

The corollary's nonzero reduced d⁰ has dlog d⁰ algebraic-logarithmic with
rational residues on the base curve: on a cover the residues are integer
orders of zeros/poles, and descend divided by ramification indices. The
independent infinity signs imply the displayed differences in couplings
divided by sqrt(a_j) are locally constant rational multiples of i. Each a_j
varies on a generic fixed shell, also for E=0, so each coupling difference
is zero. No active-coupling hypothesis is needed. If E differs, leading
shell division and formal recursion put the entire intertwiner in (h).

The sentence saying dilation supplies the **only relation** outside the class
is false: electron exchange interchanges Z₁ and Z₂, and rotations/parity supply
other relations. These are pullbacks rather than symbols in the present class.
The given dilation identity itself has the right scaling. Also replace
“R any” by a multiplier in the same meaningful formal calculus; allowing
arbitrary singular inverses of h would defeat the statement.

## 5. Independent general spherical-Hessian derivation

Here the repaired sector algebra of §1 is assumed. Put P=sqrt(π²), n=π/P,
z_j=q_j·n. At a generic point of C, p₁,p₂ are independent in n-perp and

    z₁ = L·p₂/P,       z₂ = -L·p₁/P,
    ε₁ = n×p₂,        ε₂ = -n×p₁,
    A_j = ∂_{p_j,n}F(n) = dF(ε_j)/P.

These z identities are exact (L's normal component does not enter).
Rotation invariance implies I_c is even under simultaneous reflection of
the two normal q coordinates. Hence its normal derivatives vanish on C
and its first transverse normal jet is Σ_k H_jk z_k. It follows directly
that g={F,I_c} has, to first order in L, the representation g=b·L with

    b = [(A₁H₁₁+A₂H₁₂)p₂ - (A₁H₁₂+A₂H₂₂)p₁]/P.

One may use the normal Hessians evaluated on the planar projections of q
as an extension of H off C. They are rotational scalars. Terms quadratic
in L do not affect Σ X_i b_i on C, and different regular decompositions
give the same result: X_i L_j is linear in L, so syzygies contribute zero
there.

Now contract the rotation derivatives with p₂ and p₁. A simultaneous rotation
about the frozen in-plane axis p₂ gives δn=-ε₁; about p₁ it gives δn=ε₂.
The covariant derivative of ε_j in either of these directions is zero at
the point: the ambient rotation of ε_j is normal to the tangent plane.
P and H are invariant. Thus

    X_{p₂} A_j = -∇²_S F(ε₁,ε_j)/P,
    X_{p₁} A_j =  ∇²_S F(ε₂,ε_j)/P.

The contracted derivatives of p₁,p₂ themselves have zero divergence. Therefore

    Σ_i X_i b_i |_C = -Σ_jk H_jk ∇²_S F(ε_j,ε_k)/P².

This proves the requested formula for arbitrary holomorphic F on the complex
unit sphere. ∇²_S is the intrinsic spherical Hessian; an ambient Hessian alone
would be wrong. The Weyl convention gives
b⋆L=bL+(iħ/2)Xb+O(ħ²), so the reduced correction is indeed
-(iħ/2)ΣX_i b_i, with the parent sign.

Since ε₁,ε₂ form a tangent basis, spanning Sym²(C²) by H forces ∇²_S F=0.
This implies F constant **locally**, even for multivalued algebraic branches:
its gradient would be a parallel vector field on a surface of nonzero constant
curvature, and the curvature identity forces that gradient to vanish. One
need not assume a globally smooth function on the real sphere or invoke
compactness. In particular “affine F” is not an additional solution.

### Independent quadratic harmonic check

For F=n_x n_y,

    ∇²_S F(u,v)=u_x v_y+u_y v_x-2 n_x n_y (u·v).

review2_checks.py constructs b from the normal jets above and differentiates
it using simultaneous rotations. At two rational momentum samples, all three
independent H coefficients agree **exactly** by symbolic arithmetic.

It also derives the reduced first-order corrections directly from the
normal jets of the explicit Coulomb primitives, without importing sector.py:

    k₁  = (i/2P²) ∇²_S F(ε₁,ε₁) B₁/(ℓ₁² r₁),
    k₁₂ = -(i/2P²) ∇²_S F(ε₁-ε₂,ε₁-ε₂) B₁₂/(|q×v|² r₁₂).

Integrating {k₁,V₁₂}+{k₁₂,V₁} on three arbitrarily oriented planar complex
orbits gives agreement with +(i/2P²)Σ H_jk∇²_S F(ε_j,ε_k), with maximum
absolute error 3.252e-16. Doubling 2400 to 4800 nodes changes the periods
by at most 7.076e-17. These are numerical convergence checks, not interval
bounds. The quadrature and scalar J integrand come from periods.py; the
normal-jet reduction and transport source are independently constructed.
The periods are nonzero; this checks a genuine S→Dᵉ harmonic.

For an end-to-end first-transport check, the same script independently
reduces F(n_p)-F(n_q), obtaining

    κ_F = (i/2NP)[-∇²_S F(ε₁,n×q₂)+∇²_S F(ε₂,n×q₁)],
    N=n·(q₁×q₂).

It checks Dk_j={κ_F,V_j} on each of the three complex planar samples;
the largest residual is 4.990e-16. Thus the mixed source is built from
solutions of the preceding reduced equations, rather than merely fitted
to the predicted Hessian period.

### Uniqueness and other terms of the same degree

Step 1 needs the following wording: every **nontrivial reduced** sector
symmetry has top degree zero and leading symbol f(p). An arbitrary
representative can have higher-degree terms in the ideal. Once the first
order equation is imposed, the three shears on C remove all q dependence;
homogeneity then forces degree zero. Two complete symmetries with the same
leading f differ by a putative symmetry of negative degree and hence are
equivalent. This is a recursive formal uniqueness statement, not uniqueness
of an isolated first transport equation.

For step 3, use Weyl calculus with an auxiliary ħ to track contributions.
The ambient Moyal commutator divided by ħ has no term linear in ħ. The
linear-ħ term at issue is generated by reducing the classical coefficients
vanishing on C. Classical F(n) has no nonzero corrections *on* C, but its
ambient transport corrections do have nonzero normal jets; those are what
must be reduced. Their second-order monodromy is g={F,I_c}, and reduction
commutes with D/continuation because the constraints are preserved by the
flow. This gives the divergence above.

Do not silently assume no homogeneous additions: a possible free invariant
addition at the previous degree must itself pass the next first-order residue
test. On C the shears then reduce it to a q-independent f(p), impossible in
negative homogeneous q degree. At the current equation a free addition has
no joint-odd source; a one-character addition is fixed by its transport up
to a D-invariant term, which cannot carry that character. Quantum terms of
order ħ² with a single potential have a single radical character, not
χ₁χ₁₂. Cubic classical potential terms have the wrong radical parity at
this degree (or the third character when Z₂ is present). Thus no same-degree
term cancels this period. This argument is needed because the original
calculus grades q degree, not couplings and ħ independently.

## 6. Null shell and Class I sector

The parent's S-sector ball certificate B uses only nonzero E. Scaling cannot
establish E=0 there. review2_null_certificate.py fills this gap with exact
input

    p₁=(1,0,0), p₂=(5i/3,4/3,0), T=0, π²=16/9,

and the same three rational-complex leaf parameters as certify.py B. The
kick 3×3 determinant is enclosed near
-97.8830037078-7.22241163934i; the normal-Hessian determinant near
528.201614286+105.484539561i. Both balls exclude zero. The energy identity
is checked as an exact rational input identity before ball enclosure, and
K·p enclosures contain zero. This extends steps 2–3 to the null shell by
the same genericity argument. The script imports the parent's ball-integral
engine; it supplies new inputs/certificates rather than a second implementation
of interval integration.

For Class I, the k₁ formula above proves the claimed r₁-odd coefficient
and sign for general F. On C, the divisor ℓ₁=0 has ℓ₁² vanishing to second
order; at a generic point B₁/r₁ is nonzero. Regularity on that mixed divisor
therefore forces ∇²_S F(ε₁,ε₁)=0. Varying p₂ at fixed n gives every tangent
direction, hence F constant. The separated exceptional loci cannot contain
that divisor: it dominates q and p on the generic sector shell. The claim
is valid for these F(n) candidates with Z₁ alone; it does not eliminate the
other conserved quantities of the one-nucleus/free-electron control. Its
Class II survivor ℓ₁/sqrt(ℓ₁²) is locally regular at generic C but has the
forbidden mixed exceptional divisor for Class I.

## 7. Scattering paragraph and status corrections

I checked the bibliographic identity of the cited
[1993 Annals paper](https://annals.math.princeton.edu/1993/138-2/p03)
and the [1997 monograph's publisher description](https://link.springer.com/book/10.1007/978-3-662-03403-3).
The latter explicitly describes existence of asymptotic velocities for a
large class of long-range interactions. These accessible sources do not
verify the exact kernel/domain assertion or a symbol expansion theorem.
I have not checked the full monograph's scattering theorems and do not
co-sign those detailed analytic assertions from these landing pages.

The raw displayed limit for unbounded x/t needs an operator topology/domain
or bounded functional-calculus formulation; physical real couplings and
self-adjoint realizations must be specified, unlike the complex-coupling
formal theorem. A classical one-centre asymptotic momentum formula does
not establish an all-orders algebraic *quantum* Weyl symbol. The full symbol
identification with the formal primitives needs its own scattering/microlocal
argument. Most importantly, Theorems 2–3 exclude algebraic symbols; they do
**not** classify all nonalgebraic symmetries or prove the words “these, and
nothing algebraic” as an exhaustive scattering-observable statement. Keep
§7 as motivation, state its hypotheses, and remove any claim of a proved
classification of the nonalgebraic remainder.

Required changes to §8: mark the sector theorem conditional on the repaired
coefficient algebra; replace the general-F Hessian verification gap by the
derivation and quadratic check here; add the E=0 planar certificates; clarify
the source-versus-primitive field statement and the analytic-versus-rational
genericity certificates. The full-space “proved with a computer-assisted
rank step” status is justified after the stated textual corrections. The
literal S-sector framework must not be marked proved as it stands.

## 8. Reproduction and completion record

Fresh commands (repository root, PYTHONDONTWRITEBYTECODE=1):

    ~/.venvs/sao/bin/python derivations/symmetry_pseudo/codex/review2_checks.py
    ~/.venvs/sao/bin/python derivations/symmetry_pseudo/codex/review2_null_certificate.py
    ~/.venvs/sao/bin/python derivations/symmetry_pseudo/codex/exactness.py

Outputs are review2_checks.txt, review2_null_certificate.txt and
review2_exactness.txt in this directory. All three completed successfully.
The new null certificate initially used equality of an interval enclosure
to zero, which is inappropriate for non-dyadic rational input; it now checks
the exact rational identity before enclosure and that the enclosure contains
zero. No failed rank/period result was discarded.

No commits. Only this codex/ directory and the two requested append-only
COLLAB entries were changed by this review. Earlier TASK_1 artifacts were
left intact.
