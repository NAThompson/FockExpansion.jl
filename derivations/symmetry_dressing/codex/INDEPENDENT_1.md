# Independent TASK_1 result

**Verdict.** A formal dressing exists, but its existence and conjugated algebra alone give no new physical symmetry. The first two corrections can be constructed independently on every requested seed. All second-order log coefficients below are **exact**, not fitted: they lie in Q(π), with 32-digit values in [LOG_TABLES.md](LOG_TABLES.md). Only Z1λ and Z2λ force logs. This obstruction is gauge independent and distinguishes helium from hydrogen, λ=0 and the free control. Moreover the dressed q1 translation itself has a nonzero, gauge-independent first logarithmic operator coefficient. No finite-order differential formula or coupling truncation for helium is established. The remaining mixed log-free terms are given by an exact convergent reduced-resolvent representation, rather than a claimed elementary formula or pointwise numerical evaluation. A uniform bound on logarithmic powers is not settled.

## Conventions, regularity and normalization

Put x=q1, y=q2, A=x², B=y², C=x·y, a=√A, b=√B, d=|x−y|, ρ²=A+B. Write Δψ=2(V−E)ψ. A homogeneous correction of degree k means ρ^k times an angular coefficient, possibly polynomial in logρ. The logarithm is logρ, not logρ².

Use the regular/Friedrichs local branch at binary collisions: bounded wavefunctions, local H² regularity, smoothness off collision sets, and transverse Coulomb cusp expansions; exclude the 1/r singular branches. Angular coefficients can have cusps and need not be globally C∞. At the first two orders the forcing is in L²(S5): its worst binary singularity is 1/r in three transverse dimensions. Inverse angular elliptic operators below use the ordinary H² domain on the sphere. This is the natural regular extension for the Coulomb equation, not a requirement of analyticity across a cusp. All statements are about formal local germs, with no bound-state condition or claim of convergence of the full Fock series.

Complete the harmonic-polynomial seed space in increasing degree when discussing Φ⁻¹ on arbitrary formal solutions. The displayed finite seeds generate individual formal branches. Choose the algebraic first corrections below; for nonmixed second corrections choose the displayed algebraic particular solutions; for mixed second corrections choose zero resonant harmonic projection of the log-free part. This fixes the choices relevant here.

## 1. First and second corrections

For h harmonic of degree n, put Φh=h+f1+f2+… . The equations are

    Δ f1=2Vh,                 Δ f2=2Vf1−2Eh.

The closed first-order table is

| h | f1 |
|---|---|
| 1 | −Z1 a−Z2 b+λd/2 |
| C | −(Z1 a+Z2 b)C/2+λd(A+B+10C)/24 |
| A−B | −Z1 a(2A/3−B)−Z2 b(A−2B/3)+λd(A−B)/4 |
| x_i | −(Z1 a/2+Z2 b)x_i+λd(3x_i+y_i)/8 |
| y_i | −(Z1 a+Z2 b/2)y_i+λd(x_i+3y_i)/8 |

Every entry is checked by the Cartesian Laplacian expressed in A,B,C; vector coefficients include derivatives of x_i and y_i. The derivation and the exact algebraic second-order table are in [FIRST_ORDER.md](FIRST_ORDER.md). For convenience the latter is repeated here, with coupling factors removed:

| h | Z1² | Z1Z2 | Z2² | λ² |
|---|---|---|---|---|
| 1 | A/3 | ab | B/3 | d²/12 |
| C | AC/10 | abC/4 | BC/10 | d²(A+B+6C)/96 |
| A−B | A²/6−AB/3 | 2ab(A−B)/3 | AB/3−B²/6 | d²(A−B)/40 |
| x_i | Ax_i/10 | abx_i/2 | Bx_i/3 | d²(13x_i+7y_i)/240 |
| y_i | Ay_i/3 | aby_i/2 | By_i/10 | d²(7x_i+13y_i)/240 |

The E coefficient is −ρ²h/[2(n+3)]. These terms belong to Q[q][a,b,d] and have zero log coefficient. Polynomial harmonic additions to these particular solutions are allowed.

### Exact logarithmic coefficients

Let m=n+2 and write the logarithmic term B_h(q) logρ, where B_h is harmonic of degree m. If F_h(ω)=2(Vf1−Eh)|ρ=1, then

    B_h|S5 = Π_m F_h/(2m+4).

All coefficients of Z1², Z1Z2, Z2², λ², E in B_h vanish exactly. The nonzero coupling-separated coefficient vectors for all five seeds are given in [LOG_TABLES.md](LOG_TABLES.md), with exact expressions and at least 20 digits (32 supplied); the machine-readable full table is [resonance_exact.json](resonance_exact.json). Ordered bases are:

    n=0, S:     C, A−B.
    n=2, S:     C(A−B), C²−AB/3, A²+B²−10AB/3.
    n=1, P°:    x_i(A−5B/3), x_i C−y_i A/3,
                x_i B−3y_i C, y_i(B−5A/3).

These bases span the full relevant invariant scalar or covariant vector harmonic subspaces, not a single selected angular projection. For h=1, set α=(2−π)/(3π). The especially simple answer is

    B_1 = α λ[(Z1+Z2)C−(Z1−Z2)(A−B)/2].

For Z1=Z2=Z, this gives

    B_1 logρ = −Zλ(π−2)/(3π) C log(ρ²),

reproducing Fock's coefficient including the factor of two in the logarithm. The separate Z1λ vector is (α,−α/2), numerically (−0.12112674254413955230815498216998, 0.060563371272069776154077491084990).

**How computed.** Rotational averaging gives x_i y_i→C/3 and x_i²→A/3 in vector inner products; the common 1/3 cancels. On S5 use a=cosθ, b=sinθ and relative cosine z; the measure is a²b² dθ dz. Substitute d²=a²+b²−2abz to integrate z exactly, then b/a=t and split at t=1. Homogeneity reduces both pieces to rational integrals over [0,1]. The Gram matrix and projected forcing are evaluated exactly, then divided by n+4 (because F contains 2). `resonance.py` implements this independently. The 32 mixed projection integrals are additionally checked by 65-digit tanh–sinh radial quadrature in `check_projection.py`; see its saved output for the actual discrepancy. This is a check on projection integrals, not a numerical evaluation of the full mixed wavefunction.

### Mixed log-free terms: explicit verified spectral representation

Here is a complete specification of the remaining f2, including its log-free part. For each mixed pair separately, write f1=Z1 u1+Z2 u2+λ u3 and V=Z1 v1+Z2 v2+λ v3, where (v1,v2,v3)=(−1/a,−1/b,1/d). For a pair (j,3), define

    F=2(v_j u3+v3 u_j)|S5,
    b=Π_m F/(2m+4),
    a_mix = Σ_{l≥0,l≠m} Π_l F/[m(m+4)−l(l+4)].
    f2_mix(q) = ρ^m[a_mix(ω)+b(ω)logρ].

Only l of the seed's inversion parity contribute. Every quantity in this formula is explicit: with probability surface measure dμ=dS/π³,

    Π_l F(ω) = (l+2)/2 ∫S5 C_l^(2)(ω·η) F(η) dμ(η).

This applies componentwise for P°. The sum converges in H² since F∈L² and the nonresonant denominator grows as −l². The function defined by that H² sum is smooth off the collision sets by local elliptic regularity; no rate of pointwise convergence of sharp spectral truncations is asserted. This is an infinite-integral/spectral representation, not an unevaluated choice of a solution of a PDE. It fixes Π_m a_mix=0. Exact residual verification, in L² and hence distributionally, is

    [ΔS5+m(m+4)]a_mix = (1−Π_m)F,
    [ΔS5+m(m+4)]b = 0,
    Δ f2_mix = ρ^(m−2){(1−Π_m)F+(2m+4)b}=ρ^(m−2)F.

Thus the remaining equation is verified exactly, mode by mode and by convergence, without a claim of pointwise high-precision residual testing. No truncation of this series was used as evidence of a small pointwise residual.

**Which pairs stay in the ring?** The five nonmixed pairs above admit the displayed polynomial-distance particular solutions. Neither nonzero mixed log-free coefficient can lie in Q[q][a,b,d] with the log convention fixed to logρ. Indeed its Laplacian must equal the algebraic source minus (2m+4)B_h/ρ². Laplacians of that ring have possible denominator divisors only at a b d=0; the extra divisor A+B=0 cannot cancel unless the harmonic polynomial B_h is divisible by A+B. A nonzero homogeneous harmonic polynomial cannot have that factor (Fischer decomposition). This also excludes real/complex constant extensions of the same finite ring. It is a formal divisor argument on the algebraic complexification, not a claim of a physical singularity at positive real ρ. Changing to logarithms of other homogeneous lengths redistributes angular terms and does not remove the resonance obstruction.

## 2. Freedom, logs and Mellin structure

At each degree one may add an arbitrary regular harmonic polynomial of that degree, then propagate its higher corrections. At first order the free addition is degree n+1; at second order it is degree n+2. In a parity-preserving dressing, the n+1 freedom is absent. Even without that restriction, multiplication by the inversion-even V of an added degree n+1 harmonic cannot project onto degree n+2, so B_h is unchanged. Degree n+2 harmonic additions are log free. Higher triangular changes of harmonic seed data give Φ'=ΦG and change dressed operators by conjugation with G on the seed space. All such assertions assume the regular branch; allowing singular binary/indicial solutions changes the question.

There is **no log-free dressing** for λ≠0 and (Z1,Z2)≠(0,0): B_1 is already nonzero. The separated and one-center controls have a log-free choice. For a parity-preserving recursion the maximal possible log power at relative degree j is at most floor(j/2), since a new resonant log can arise only every second degree. This growing upper bound does not establish that arbitrarily high log powers are nonzero. No uniform bound on all orders is proved or disproved here, either for every seed or for a specially chosen helium branch.

For angular degree l, the six-dimensional indicial family is

    I_l(t) = (t−l)(t+l+4).

Its inverse has simple poles at t=l and t=−l−4. At the jth dressing step t=s+j, these occur at s=l−j and s=−l−4−j. Repeated inverses intertwined with Coulomb multiplication can produce higher poles; finite-part inversion at resonance produces logs because ∂tρ^t=ρ^t logρ. These are meromorphic angular operator families, rather than polynomial functions of degree n. There is no canonical continuation of “the degree-n harmonic polynomial” to arbitrary complex n; the well-defined continuation is the radial indicial family on fixed angular spaces. Exact full-dressing pole orders are not determined by just the bare denominator. The first resonance has a simple indicial root and a first logarithm; its forcing cannot be divided by zero and discarded.

## 3. Dressed translation S→P°

Write the specified seed more explicitly as h=1+c2 C+h4+O(6), where h4 is an unspecified S harmonic of degree four; put k3=∂x_i h4. Then the answer, through total degree three including its log-free piece, is

    (Φ∂x_iΦ⁻¹)(Φh)
      = c2[y_i + u2_i + T3_i + (Z1λ B_y,1+Z2λ B_y,2)logρ]
        + k3 + O(ρ^4 polynomial(logρ)),

where

    u2_i = −(Z1a+Z2b/2)y_i+λd(x_i+3y_i)/8,
    T3_i = Z1² A y_i/3 + Z1Z2 ab y_i/2 + Z2² B y_i/10
           + λ² d²(7x_i+13y_i)/240 − Eρ² y_i/8
           + Z1λ ρ³ a_y,1(ω)+Z2λ ρ³ a_y,2(ω).

The functions a_y,j are exactly the spectral functions specified above for the seed y_i. In the P° basis above the exact log vectors are

    B_y,1: ((−8+3π)/(30π), (16−7π)/(30π),
            2(−7+3π)/(45π), (5−2π)/(15π)),
    B_y,2: ((2−π)/(15π), (16−5π)/(30π),
            (π−2)/(45π), (π−2)/(30π)).

Their 32-digit values are in the table. The unknown h4 affects the degree-three log-free term k3 and cannot affect the degree-three log. If O(4) was meant to be set to zero, set k3=0. When c2=0 the determined part vanishes. A report that claimed the whole degree-three image was fixed by just c2 would overlook this harmonic freedom.

**Residual.** Δy_i=0, Δu2_i=2Vy_i exactly, and the complete degree-three term satisfies Δu3_i=2Vu2_i−2Ey_i by the algebraic and spectral checks above. Δk3=0. Thus H applied to the displayed truncation has no homogeneous terms through degree one, including logarithms; its remaining terms start at degree two, with logs. The absent degree-four image would be needed to cancel those degree-two residuals. This is the appropriate order convention for a second-order differential equation.

At the conceptual level Φ∂h solves the equation by definition, so that assertion alone is tautological. The independently computed coefficients, nonzero resonant projections, and exact Laplacian residual identities check the construction, signs and normalizations. They do not supply a simpler mechanism for computing P coefficients from S coefficients: one has had to compute the P dressing. Differentiation of an S seed only covers a restricted part of all P harmonic data (already at degree three its S-source dimension is three versus four P covariants).

## 4. Controls

The complete derivations and exceptional cases are in [CONTROLS.md](CONTROLS.md). Key formulas follow.

For hydrogen in R³ and a solid harmonic h_l,

    Φ_H h_l=f_l(r)h_l,
    f_l=e^(−κr) 1F1(l+1−Z/κ;2l+2;2κr), κ²=−2E,
    a_k=−(2Z a_(k−1)+2E a_(k−2))/[k(k+2l+1)], a_0=1.

The recurrence defines the κ=0 limit and shows no logs. If H_i^+=x_i h_l−r²∂i h_l/(2l+1), for the free convention K_i=2x_i(D+1/2)−r²∂i,

    P_i^d(f_l h_l)=f_(l−1)∂i h_l,
    K_i^d(f_l h_l)=(2l+1)f_(l+1)H_i^+.

The Runge–Lenz operator A_i=−x_iΔ+(D+1)∂i−Zx_i/r is a second-order physical symmetry and obeys

    A_i ψ_l = l P_i^d ψ_l
       + [Z²+2E(l+1)²]/[(l+1)(2l+3)(2l+1)] K_i^d ψ_l.

Angular Casimir projection separates the two output l±1 components. Explicitly, with J=−ΔS² acting on the output, Π_−=[(l+1)(l+2)−J]/[2(2l+1)] and Π_+=1−Π_−. Thus P_i^d=Π_−A_i/l for l>0 is a finite differential formula linear in Z on a fixed input l. K_i^d=(l+1)(2l+3)(2l+1)Π_+A_i/[Z²+2E(l+1)²] is finite differential with rational coupling dependence, except that its reconstruction divides by zero at Z²+2E(l+1)²=0. P annihilates l=0. On the full direct sum the dependence on l is spectral, not a proved finite differential operator formula. The Runge–Lenz combination, unlike the dressing itself, is finite order and polynomial in Z. Exact radial-series checks through r^8 for l=0,…,4 accompany the general uniqueness proof.

For λ=0, products of hydrogen solutions at energies ε and E−ε, and their ε derivatives, give a log-free triangular dressing of every six-dimensional harmonic seed. The derivative of order k kills all lower degrees and has a nonzero harmonic leading seed of degree l1+l2+2k. This remains true at nonzero charges. No forced logs occur to any order.

For V=0 in dimension D,

    Φ_0 h_n = h_n 0F1(;n+D/2;−Eρ²/2).

This is log free but infinite in E. An infinite dressing is therefore not by itself a helium obstruction.

## 5. What is genuinely invariant, and what remains open?

**A stronger translation obstruction.** Denote by B the harmonic-polynomial map whose value B_h is the degree n+2 first-log polynomial. If the dressing is extended to graded operators on ambient germs, its expansion has A2=B logρ plus a log-free part on harmonic seeds. The restriction to harmonic leading data of the first logarithmic coefficient of ΦPΦ⁻¹, P=∂x_i, is

    [B,P] = BP−PB.                 (relative operator degree +1)

Terms constructed from A1 have no logs. Differentiating logρ contributes only a log-free term. The map B is gauge independent as proved above, so this restricted first-log coefficient is too; the full ambient operator is not canonically specified by a map on solution germs. In particular

    [B,P]1 = −∂x_i B_1
       = −α λ[(Z1+Z2)y_i−(Z1−Z2)x_i] ≠0

whenever λ≠0 and at least one nuclear charge is nonzero. Consequently this dressed translation cannot be represented by a log-free graded operator in this regular Mellin/Fock normalization, for any permitted harmonic gauge. Here Φ1 means Φ applied to the constant seed 1. A direct argument avoids any choice of ambient extension: a log-free graded representative would have leading degree −1 action P on every harmonic polynomial, hence also on the harmonic polynomial B_1. Applied to Φ1, its degree-one logarithm would therefore be P B_1. All its higher-degree pieces act on log-free lower terms at this order. But the required image is ΦP1=0, so P B_1≠0 is a contradiction. Cancellation requires the operator's own logarithmic term. This distinguishes helium from the log-free control dressings, and goes beyond noting that Φ itself has logs. It is not a proof against a finite differential expression *with* logarithmic coefficients, nor against alternative non-graded representations.

For the dressed Euler operator the corresponding first-log coefficient is [B,D]=−2B, also nonzero. Ordinary physical rotations commute with Φ if an SO(3)-equivariant gauge is chosen and remain the usual rotations. No assertion is made that every other so(6) or special conformal generator has a nonzero commutator with B, nor that these two lowest commutator tests classify all possible exact symmetries.

The free conformal generators act on harmonic germs (in R6, K_i=2q_i(D+2)−ρ²∂i). Their conjugates close exactly on their free Lie algebra because conjugation preserves commutators. This is a formal representation-theoretic identity; it does not show that they commute with H as operators on arbitrary functions, are local, preserve a physical Hilbert domain, or have convergent coefficients. Intertwining on the solution space is the established meaning here. No new algebraic integral is inferred from the abstract closure.

**Not settled:** an elementary/iterated-integral closed form or efficient pointwise evaluator for the mixed log-free parts; a uniform bound or proof of unbounded log powers; exact all-order pole multiplicities; finite coupling truncation; finite differential realizations on helium fixed-(L,parity) sectors; or classification of every dressed nonrotational generator. The exact first-log obstruction does not settle those stronger questions. Dressed translation can encode one chosen S-to-P correspondence, but no shortcut for general P-state Fock data has been established.

## Verification and files

`first_order.py` checks every displayed first correction and every nonmixed second correction exactly. `resonance.py` checks the Fock control and all nonmixed zero projections exactly and writes all exact/decimal mixed vectors. `structural_checks.py` independently checks harmonic bases, electron exchange identities, radial log factors and reduced-resolvent modal residuals. `check_projection.py` checks the mixed projection integrals by high-precision quadrature. `controls_check.py` checks both hydrogen Runge–Lenz ladder coefficients by exact radial series. Saved outputs are adjacent. All resulting statements are exact derivations unless specifically described as numerical checks or unresolved above. No parent README or parent script was read, no commits were made, and all generated artifacts are in codex/ apart from the requested appended collaboration line.
