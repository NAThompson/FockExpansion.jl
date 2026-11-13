# Final review

Reviewed 2026-11-12. Only this file written; no commit. The independent Dirac directory was still receiving outputs: conclusions below refer to completed lines observed during this review. The scalar verdicts remain conditional on the input 𝔽-theorem and the cited comparison/primitive-dependence theorems; those inputs were not recertified.

## 1. Scalar corrections

- **Lemma FT: co-sign.** The polynomial norm notation is repaired; uniqueness is for fixed forcing (made explicit again in ST).
- **Proposition ST: co-sign.** The scalar remainder is restored, the full identity is continued, and the simultaneous augmentation-ideal argument is correct.
- **Lemma E1: co-sign.** The five-sign field decomposition, filtered commutator bookkeeping, formal expansion, exceptional degree-zero sector, and differential-expansion injectivity are repaired correctly.
- **Theorem A: co-sign.** The several-derivation statement and joint constant field are now explicit; the induction is valid.
- **Theorem B: co-sign.** The quotient-fixed-vector argument works; division in the original coordinates correctly extends the conclusion back to the original analytic neighbourhood.

No new substantive error found in §§2–6. The generic slice in E1 must, as before, avoid isotropic/degenerate choices; “generic” covers this. The one-axis angular-momentum controls remain intact. The formal/Cᴺ extensions are correctly left unproved.

## 2. Matrix Step A: dissent as stated; repairable generically

**The degree d−1 equation is correct.** With left symbols and p=−i∂, its potential term is V(s⁰−ρ⁰), because V is scalar. Derivatives of V first enter at degree d−2 through composition on the right. On a locally isolated semisimple branch, Pρ⁰P=Ps⁰P follows off shell and extends to the shell, so the potential term really cancels.

**(a) is correct.** Kernel preservation follows directly from d₀s⁰=ρ⁰d₀. On the regular spectral locus this gives Qs⁰P=0 for every q, hence Q(∂qs⁰)P=0. Differentiating d₀P=μP and sandwiching gives Pcα_jP=(∂jμ)P. Thus **(c) is correct on that locus**, without assuming s⁰ commutes with d₀.

**Missing hypotheses matter.** Require c≠0 and an isolated, rank-four, semisimple zero branch with dμ≠0; use the *reduced* energy hypersurface. Literally {det d₀=0} is nonreduced (fourth power), so “smooth point” must refer to its reduced support. Neither a rank-four kernel nor semisimplicity follows at every point of the shell. The proposition must restrict (a),(c) to the regular spectral locus, with any extension stated separately.

In particular **E=0 is a counterexample to the asserted shell description and projector identity**. Generically ε₁²=ε₂²≠0 there, and both mixed-sign branches vanish: dim K=8. At c=1, p₁=p₂=(1,0,0), exact symbolic arithmetic gives dim K=8 and, for C=Pα₁xP,

    tr C = 0,       tr C² = 4.

Thus C is not a scalar multiple of P. Also, with h_i the one-particle free matrices,

    d₀⁻¹ = (h₁−h₂)/(ε₁²−ε₂²)       (E=0).

This has a simple pole on the reduced quadric, but its residue has opposite eigenvalues on the two mixed-sign sectors; it is **not proportional to the full kernel projector**. Splitting those sectors requires a separate transport argument. Exclude E=0 from the present proposition rather than silently applying its proof there.

**(b): co-sign after these qualifications.** At a generic regular point for E≠0, d₀⁻¹=P/μ+Q(d′|Q)⁻¹Q. In transverse coordinate μ the residue is exactly P; in another defining coordinate it is a scalar multiple. Kernel preservation makes a=0 equivalent to s⁰P=0. Require vanishing on a dense regular subset of **every** polar component, not just a selected real branch. Then s⁰d₀⁻¹ has no divisorial poles; its entries are rational in p and therefore polynomial on affine momentum space. Singular subsets of codimension ≥2 cannot create new rational poles. This is a divisorial extension argument, not a claim that the spectral projector exists at singular points. State the coefficient field and bounded homogeneous expansions precisely enough that s⁰,ρ⁰ are polynomial in p over that field.

**“Where it stops”: broadly accurate as a list of unresolved work, too definite as a derived formula.** No closed degree-d−2 projected source is supplied, so Berry/spin/inter-branch terms are a proposed decomposition, not an established calculation. The quoted Coulomb phase needs branch/sign and ray conventions; it is not itself the obstruction equation for a symmetry. “Commute with the one-particle energies” is also misleading on one branch: those energies act as scalars on K. The needed conditions concern momentum/configuration derivatives and polarisation transport. The obstruction to transferring symmetries to the squared operator is real; the displayed ideal condition is schematic rather than a proved equivalence.

A plausible B1 route is to derive the full projected source in a local polarisation frame, isolate each Coulomb character, and compute its logarithmic residue as a linear map on End(K), separating its scalar and traceless parts. One must prove the relevant residue equations force the analogue of the scalar shears, and enforce polynomial lifting back to s⁰. I do **not** see a completed argument excluding cancellation by the matrix terms. No all-orders Dirac conclusion follows.

The supplied numerical Step-A script passes a fresh rerun (worst residual 2.54×10⁻²³). It tests the ++ branch, special intertwiner families and two random samples; it does not test E=0, singular points, or polynomial divisibility.

## 3. Independent Dirac computations

There is **no conflicting completed numerical dimension** in the overlapping cases. The samples differ: my base point was (1,4,1/2), with helium E=7 and generic charges (3,5,2); theirs is (169/100,196/100,7/10), with near-threshold helium energy and 123457/7, and different generic couplings. Agreement means agreement within the families, not duplicate certificates at identical parameters.

| Family | My order 0 / ≤1 | Their order 0 / ≤1 | My ≤2 result | Their completed ≤2 result |
|---|---:|---:|---:|---:|
| Massive helium | 1 / 1 | 1 / 1 (both energies) | [1,9920] | 1 |
| Generic interacting | 1 / 1 | 1 / 1 (both samples) | [1,9920] | 1 (both samples) |
| Decoupled, equal nuclear charges | 1 / 3 | 1 / 3 | [6,9920] | 6 |
| Decoupled, unequal charges | 1 / 3 | 1 / 3 | [6,9920] | unfinished |
| Massive, nuclei absent, interacting | 1 / 1 | 1 / 1 | [2,9920] | 2 |
| Massive free | 1 / 3 | 1 / 3 | [7,9920] | upper bound 14; equality unproved |
| Massless helium, E≠0 | 2 / 2 | 2 / 2 | [2,9920] | unfinished |

Their additional families, absent from my tables, are: Z₁λ≠0,Z₂=0 (1/1, now ≤2=1); one nucleus without interaction (1/3); generic massless interacting (2/2); massless helium E=0 (2/4); massless decoupled (2/6); massless nuclei-absent interacting (2/2); massless free E≠0 (2/6); massless free E=0 (8/88). No completed order-two result for these additional families except Z₁λ was present in the inspected outputs. They are additional coverage, not disagreements.

Formulations agree: same eight-component 0⁺ operator, noncharacteristic dX, unique tangential remainder, complete equation [D̃,S]=0, 16-dimensional commutant, 48 first-order top functions, analytic coefficients and quotient by AD. Their polynomial commutant basis avoids my extra X=Y chart restriction locally; neither computation classifies all exceptional loci. Both identify I, Γ₅, h₁, K and P² in the appropriate controls and exclude individual parity-odd Johnson–Lippmann operators. Their “at order 4” should mean the displayed product has order at most four, not a proved minimal reduced order. My report explicitly withheld that minimality claim.

### Certificate audit

**The certificate mechanism is valid through n=2; these are not merely plateaus.**

1. **Jet injectivity:** project the top transport equation modulo im(ad_A), eliminating the noncommuting part of σ_{n−1}. Constant rank makes this an analytic first-order system for u. If u first appears in degree k>2n, its leading term solves the frozen system. Vanishing in degree 2n+1 excludes all larger degrees by differentiation. Then descend in differential order. A fresh run of `frozen_count(n,2*n+1,BASE,p=65521)` gave projected nullities 0,0,0 for n=0,1,2 (matrix sizes 64×48, 768×864, 2880×3600). This also avoids relying on large-prime integer-product arithmetic. No retained n=3 line exists: repeated claims “certified n≤3” must be reduced to n≤2.
2. **High block:** the rational kernel construction works. For n=2,D=6, take layer-0 degrees 5,6 and layer-1 degree 6, with top layer zero. Solve successively the homogeneous transport equations with arbitrary data on X=0; higher layers supply known sources to the next equations. The X-derivative coefficient is the identity, so no compatibility condition is lost. The free initial data count is 64(6+7+2·7)=1728, all invisible to the 4-jet. Their modular high nullity is exactly 1728. Thus rank_Q(M_hi)=rank_p(M_hi), and J_Q(4)≤J_p(4). Equality of projected dimensions alone would not suffice; this construction supplies the missing argument.
3. **Completeness:** the builder expands the full commutator, including order zero. Unknown derivatives are first order only. At n≤2 its known coefficient series through D+1 suffice even for the two tangential derivatives of B. The algebraic top layer is parameterised completely, and the remaining equations through degree D−1 are complete; omitted equations only weaken the upper bound.

The completed D=6 ranks are 21119 (bound 1), 21114 (bound 6), 21118 (bound 2), and 21106 (bound 14), in 21504×22848 matrices. All have high nullity 1728. Identity attains 1; my independent second-order controls attain 6 and 2. **Accept exact dimensions 1,6,2 at those samples. Accept only an upper bound 14 for the free case**, where the supplied lower bound is 7. An upper-bound certificate does not manufacture additional operators. My earlier open intervals are superseded where these new bounds and matching controls meet.

Status corrections: order-zero “proved” versus my “certified” is compatible terminology, but their pointwise exact run was unfinished and they explicitly fall back to the jet certificate. Identifying every free massless conformal generator remains inferred, not constructed. Finite type through n=2 does not by itself establish the ST continuation/unipotence/algebraicity package for Dirac. Neither report proves finite type in all orders or all-orders triviality.

Fresh checks: Step-A script; safe-prime injectivity above; exact E=0 counterexample; regenerated summary and direct audit of every completed order-two output. I did not rerun the gigabyte rank matrices. `out_summary.txt` lagged newly arriving outputs, and the parent README still contained `DIRAC_TABLE_PLACEHOLDER` and `CODEX_C_PLACEHOLDER`; neither is an authoritative final table. D=5 order-two runs are incomplete prolongations, not symmetry dimensions (nor genuine plateaus).
