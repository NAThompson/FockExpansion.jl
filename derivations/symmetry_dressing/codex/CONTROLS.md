# Independent controls and invariant content

Conventions: Δψ=2(V−E)ψ. All statements concern formal germs at the origin, smooth away from pair collisions, with the usual bounded/cusp branch at each binary collision. Angular coefficients may have Coulomb cusp regularity; they need not be smooth functions on the entire sphere. No assertion about global normalizability follows from a formal germ.

## Hydrogen: exact dressing

For a solid harmonic h_l on R³, put ψ_l=f_l(r)h_l. The unique regular radial normalization f_l(0)=1 obeys

    f_l''+2(l+1)f_l'/r+(2Z/r+2E)f_l=0,
    f_l(r)=exp(−κr) M(l+1−Z/κ,2l+2,2κr), κ²=−2E.

The expression is independent of the sign of κ by Kummer's identity; E=0 is its analytic limit. A formula valid without choosing κ is

    f_l=Σ a_k r^k, a_0=1,
    a_k=−(2Z a_{k−1}+2E a_{k−2})/[k(k+2l+1)].

Here a_negative=0. Every denominator is nonzero for k>0 and l≥0: there are no logs. At E=0, f_l=0F1(;2l+2;−2Zr). At Z=0, f_l=0F1(;l+3/2;−Er²/2).

Use the free conformal convention K_i=2x_i(D+1/2)−r²∂_i. Define H_i^+=x_i h_l−r²∂_i h_l/(2l+1), a harmonic polynomial of degree l+1. The exact dressed actions are

    P_i ψ_l = f_{l−1} ∂_i h_l,
    K_i^d ψ_l = (2l+1) f_{l+1} H_i^+.

The first is zero when l=0. These formulas completely specify the operators on sums of regular angular sectors. They do not assert a finite order, globally local differential realization of P or K.

## Relation to the physical Runge–Lenz operator

In units used here, take

    A_i=−x_i Δ+(D+1)∂_i−Z x_i/r.

It commutes with the hydrogen Hamiltonian. On its fixed-E kernel it equals (D+1)∂_i+Zx_i/r+2Ex_i. Direct differentiation gives

    A_i(f_l h_l)=(l f_l+r f_l')∂_i h_l
                 −[(l+1)f_l'+Z f_l]x_i h_l/r.

Consequently the exact ladder identity is

    A_i ψ_l = l P_i ψ_l + C_l/(2l+1) K_i^d ψ_l,
    C_l=[Z²+2E(l+1)²]/[(l+1)(2l+3)].

Proof: A preserves the solution space, its output has only angular degrees l−1 and l+1, each regular radial branch is unique, and their leading coefficients are l and C_l. The latter follows from a_1=−Z/(l+1) and a_2=[Z²/(l+1)−E]/(2l+3). Thus this is an exact identity, not merely a two-term radial check.

Let J=−Δ_S² (eigenvalue j(j+1)), understood as the angular Casimir. On vector components of A_iψ_l the lower/upper projectors are respectively

    Π_−=[(l+1)(l+2)−J]/[2(2l+1)],
    Π_+=[J−l(l−1)]/[2(2l+1)].

For l>0, P_iψ_l=Π_− A_iψ_l/l. For C_l≠0, K_i^dψ_l=(2l+1)Π_+ A_iψ_l/C_l. Hence on a fixed input l they have finite differential formulas, with l-dependent constants, through the second-order Runge–Lenz operator and angular Casimir. On the full direct sum the dependence on l is spectral and is not a finite differential operator claim. At C_l=0 (the bound-state upper-ladder termination condition), Runge–Lenz loses the raising component although the formal dressed K remains nonzero. The division formula cannot be used there. This exception matters at fixed bound-state energy.

These formulas demonstrate an actual simplification in the hydrogen control: a specific coupling-polynomial second-order conserved operator combines dressed ladders. They do not show that an individual dressed generator is polynomial in Z globally on all l.

## λ=0 and free controls

For λ=0, the operator is H_1+H_2−E. Products

    f_{l1}(r1;Z1,ε) h_l1(q1)
    × f_{l2}(r2;Z2,E−ε) h_l2(q2)

are exact regular solutions for every separation parameter ε. They have convergent power series in r1,r2 and no logarithms. Linear combinations and ε derivatives provide all free six-dimensional harmonic leading seeds: for fixed (l1,l2), a six-dimensional harmonic seed of degree l1+l2+2k is the unique (up to scale) combination of r1^(2a)r2^(2b)h_l1h_l2 with a+b=k. The kth ε derivative of the product above has no term below this degree, and a nonzero leading harmonic polynomial of exactly this type (the Z-free lowest coefficient in the energy derivative). Consequently a log-free triangular dressing exists for every harmonic polynomial seed. This proves absence of a forced log obstruction in the separated control; an arbitrary deliberately logarithmic choice of homogeneous additions is not being asserted impossible.

For V=0 in dimension d, the canonical O(d)-equivariant dressing is

    Φh_n = h_n 0F1(;n+d/2;−Eρ²/2).

Indeed Δ(ρ^(2k)h_n)=2k(2n+d+2k−2)ρ^(2k−2)h_n. There are no positive-degree resonances in this radial series. This free fixed-E dressing is already infinite in E: infinitely many terms alone do not diagnose a new interacting symmetry.

## Gauge, poles, and what is invariant

Write ψ=Σρ^k Σ_p(logρ)^p u_kp(ω). On an angular harmonic of degree m in d=6, the indicial denominator for a homogeneous term of degree t is

    I_m(t)=(t−m)(t+m+4).

Its simple roots are m and −m−4. At t=m, Δ[ρ^m logρ Y_m]=(2m+4)ρ^(m−2)Y_m. Thus a nonzero resonant forcing projection necessarily produces a log, with coefficient equal to that forcing projection divided by 2m+4. The factor 2 in Δψ=2(V−E)ψ must be retained.

For a leading h_n, Φ¹ solves Δu_(n+1)=2Vh_n. Its freedom is an added harmonic of degree n+1. Φ² has freely added harmonics of degree n+2, while its first log coefficient is

    ρ^(n+2)logρ × [2 Π_(n+2)(V u_(n+1)−E h_n)]/(2n+8),

where Π acts on sphere restrictions, with the radial factors implicit. The E projection vanishes by orthogonality. Adding a harmonic of degree n+1 to u_(n+1) cannot change this coefficient: V is inversion-even and the resulting forcing has opposite parity to degree n+2. In a parity-preserving dressing this Φ¹ harmonic freedom is absent in the first place. Adding a log-free harmonic at degree n+2 changes no first-log coefficient. Hence a nonzero first resonance is an honest obstruction to a log-free dressing with the prescribed leading normalization, independently of these choices.

More generally different dressings are Φ'=ΦG, with G a filtration-unipotent automorphism of the harmonic seed space (assuming the formal parametrization by harmonic data has been established). Dressed actions then change by ΦG S G⁻¹Φ⁻¹. Individual dressed coefficients are not invariants. Their commutators always reproduce the free seed algebra by conjugation; this is tautological and proves neither locality nor analytic convergence. Dilation acts on leading harmonic data with eigenvalue n, including the conformal constant where appropriate; fixed physical E does not mean ordinary spatial dilation preserves the physical equation.

Mellin continuation makes the indicial inverse meromorphic with the above simple poles, shifted by each recurrence step. Products of successive inverses and angular/multiplication operators may create higher poles. Log powers correspond to generalized homogeneous terms/residues at resonances. The bare indicial family alone does not prove the exact pole orders of the full dressing, nor a uniform bound or unboundedness of log powers. Analytic continuation of arbitrary degree-dependent angular harmonic data also requires a specified operator family: replacing integer n by a complex symbol is not by itself a canonical continuation.

## Limits of the conclusions

A verified nonzero helium first-log coefficient distinguishes it from both log-free controls in the preceding normalization. This file does not independently compute that helium coefficient. Its existence obstructs a log-free *dressing*, but does not on its own prove that every nonrotational dressed generator contains logs, fails to truncate, or fails to admit a differential formula on fixed-(L,parity) sectors: commutators can cancel terms. Those stronger nonexistence claims require additional arguments and remain unresolved here.

Likewise dressed P applied to a dressed seed is, by definition, Φ∂h. Checking its equation by this identity is tautological. An independently evaluated differential residual of explicit coefficients checks the actual construction. It does not convert the dressing into a way to infer all P-state coefficients from arbitrary S-state data: independent harmonic data in the target remain, and computing Φ in that target is still needed unless a simpler intertwiner has been established.

## Exact supplementary verification and separated-control proof

`controls_check.py` verifies the Runge–Lenz decomposition by independent radial coefficient comparison through r^8 for l=0,…,4, with exact Z=7/3 and E=−11/5. It checks the coefficient of H_i^+ and, for l>0, of ∂_i h_l separately. All checks pass; output is `controls_check_output.txt`.

Here is a general justification of the λ=0 energy-derivative construction, including nonzero Z. The radial recurrence proves inductively that a_m(Z,ε) is a polynomial in ε of degree at most floor(m/2). Its highest energy coefficient at even degree is

    [ε^a]a_(2a)(Z,ε)=(-1)^a/[2^a a! (l+3/2)_a].

Indeed reaching energy degree a in radial degree 2a requires using the E branch of the recurrence a times; every Z branch consumes one radial degree without increasing energy degree. Thus this coefficient is independent of Z. In a product a_j(Z1,ε)b_(m−j)(Z2,E−ε), the energy degree is at most floor(j/2)+floor((m−j)/2)≤floor(m/2). Its kth ε derivative therefore vanishes for m<2k, including all Coulomb-dependent terms there. At m=2k only even j=2a survive, and the coefficient after differentiating is

    c_a=(-1)^a k!/[2^k a!(k−a)! (l1+3/2)_a (l2+3/2)_(k−a)], 0≤a≤k.

In particular it is nonzero. The leading polynomial is Σ_a c_a r1^(2a) r2^(2(k−a)) h_l1 h_l2. The Laplacian recurrence

    c_(a+1)·2(a+1)(2l1+2a+3)
      +c_a·2(k−a)(2l2+2(k−a)+1)=0

proves it harmonic and determines all coefficients uniquely up to scale. Tensor Fischer decomposition decomposes every six-dimensional homogeneous polynomial into products r1^(2a)r2^(2b)h_l1h_l2; taking the total harmonic kernel leaves precisely this unique radial combination for each (l1,l2,k). Thus the construction spans every six-dimensional harmonic leading seed. This establishes the claimed log-free dressing for λ=0 without assuming Z=0. The script also checks these cancellations and harmonic recurrences for k=0,…,4 and three (l1,l2) pairs at nonzero exact Coulomb charges.
