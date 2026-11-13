# Third review of the all-orders symmetry claim

## Separate final verdicts

**(a) All-orders theorem in 𝔽: CO-SIGN.** The section 3 sign correction is now correct, including the qualification that τ = 0 may be chosen. The remaining wording requests from REVIEW_2 have been incorporated. Together with the proof audit in that review, this removes my outstanding condition on endorsement of the theorem for Z₁λ ≠ 0, arbitrary Z₂ and E, including E = 0, in the stated coefficient field. This is a mathematical review, not a machine-checked proof.

**(b) Order ≤ 6 analytic-coefficient statement: CO-SIGN within the stated sampled/generic scope.** The new exact high-only kernel certificate repairs the characteristic-zero gap identified in REVIEW_2. I independently assembled the relevant columns, proved why their potential terms vanish after truncation, and verified the reported kernel counts through n = 6 using those independently derived columns. The weighted injectivity lemma then gives constants only for the bottom-row specialisations actually computed at each order. The continuation and Zariski-open arguments now have a valid uniform high-rank upper bound. This endorsement does not assert the analytic-coefficient statement at every complex coupling, or at order ≥ 7.

One distinction matters: **the entire M_hi is not potential independent. Only its two top degree layers are.** The README and certificate use the latter, sufficient claim. Interpreting their argument as asserting potential independence of the whole high block would be false. No further proof repair is needed on this account.

## 1. Independent structural check

I wrote `review3_checks.py`, with output in `review3_checks.txt`. The assembly begins with the commutator [Δ−U, a∂^α], discarding a∂^αH. It does not call the author's `template` to construct its templates or columns.

For α₁ ≤ 1, k = |α|, the terms are:

* (Δa)∂^α and 2(∂ᵢa)∂^(α+eᵢ);
* a Σ_{0<δ≤α} binom(α,δ)(∂^δU)∂^(α−δ);
* when α₁ = 1, reduction of the i = 1 gradient term by
  ∂₁² = U − ∂₂² − ∂₃², with the ordinary Leibniz rule for ∂₂^α₂∂₃^α₃U.

This is a separate derivation from the author's reduction of HS. In particular it shows directly that every surviving potential term has coefficient-derivative order |κ| ≤ 1 and output differential order |β| ≤ k−1. No product of two potential factors is needed in this reduced representative.

For D = 2n+5 and slope 1, D_k = n+5+k. Computing the equation limits from these independent templates gives exactly

    L_β = min(2n+3, n+3+|β|).

This agrees with the builder's limits for every β through n = 6. For a column in either top layer, |m| ≥ D_k−1 = n+4+k. Its potential contributions have Taylor degree at least

    |m|−|κ| ≥ n+3+k > n+2+k ≥ L_β.

Multiplication by an analytic potential jet cannot lower that degree. Thus every potential contribution is dropped, for arbitrary analytic U, at every regular base point. This proves the structural claim without relying on a Coulomb-specific numerical comparison.

I also assembled the sparse integer columns themselves. For each n = 2,…,6, every column in both top layers was compared exactly for U = 0 and for a nonconstant integer polynomial U exercising derivatives in all three coordinates. Counts were respectively **807, 1994, 4130, 7611, 12901**. All comparisons passed. All independently derived templates also agree, term for term after cancellation, with the author's templates; that comparison is a check after assembly, not its source.

For clarity, a counterexample to independence of the *whole* high block is already a = y₁³, α = (0,1,0), U = y₂. The commutator contains a(∂₂U) = y₁³ in the β = 0 equation. This equation is retained for n = 2,…,6, and this column is high because 3 > 2|α|. Changing U changes M_hi. It does not change either top layer.

The kinetic row grading is also consistent: a layer-t column maps only to rows with |r|−|β| = n+3−t, and preserves the three parities αᵢ+mᵢ. I checked these properties on the independently assembled columns. They justify the layer/parity decomposition used in the certificate.

## 2. Exact kernel vectors and characteristic-zero inference

I reran `certificate(n)` for n = 2,…,6 after substituting the independently derived commutator templates. The author's CRT/rational-reconstruction routine was reused; this was not an independent implementation of rational reconstruction. Its exact integer residual checks therefore ran on columns obtained from my separate derivation, rather than relying on the author's helium cross-check. I inspected the reconstruction and verification logic as well.

Each accepted vector is cleared of denominators and checked by summing the integer columns with its integer coefficients. The code requires every resulting row entry to be exactly zero. Reconstruction failures cannot become false certificates: they would fail the residual or count assertions. Independence is also certified: a vector has a nonzero value at its own free coordinate and zero at every other free coordinate. The free coordinate is separate from every pivot coordinate, and the column supports of different blocks are disjoint. Extending each vector by zero gives an independent high-only vector in the full truncated matrix, for every potential.

The fresh run verified:

| n | high columns h | exact independent high-only vectors N | uniform upper bound h−N on high rank |
|---|---:|---:|---:|
| 2 | 1509 | 161 | 1348 |
| 3 | 4009 | 340 | 3669 |
| 4 | 8844 | 615 | 8229 |
| 5 | 17244 | 1006 | 16238 |
| 6 | 30772 | 1533 | 29239 |

All vectors counted here are supported in the top layer; the second layer contributes no kernel vectors. As a separate check avoiding CRT entirely, I computed the rational rank of the independently assembled n = 2, layer 0, parity (0,0,1) block: 115 columns, rank over ℚ **74**, nullity **41**, also rank 74 modulo 65521.

I checked all 72 printed rows across the eight `out_cert_n*_D*.txt` files: in every row, J_w(max)−J_w(0) equals the corresponding N above. These printed ranks were not all recomputed in this third pass. REVIEW_2 already reproduced all n = 4 cases and selected n = 5,6 cases with a freshly compiled elimination engine; the n = 2,3 ranks were also reviewed previously. The new work here addresses the missing structural and characteristic-zero step, not a new independent full-matrix rank computation at order 6.

The repaired inference is valid. Over any characteristic-zero field K containing the potential jets, the universal integer kernel vectors give

    rank_K(M_hi) ≤ h−N.

At a rational specialisation with good reduction modulo p,

    J_K = l − rank_K(M) + rank_K(M_hi)
        ≤ l − rank_p(M) + h−N.

When the modular high nullity is N, the right side is exactly the printed J_p. At the sampled points, the modular high rank h−N and this exact upper bound also sandwich the characteristic-zero high rank, pinning it to h−N. No subtraction of two uncontrolled modular rank bounds remains.

For the helium rows this gives:

| n | low columns l | full modular rank | exact high rank | resulting projected upper bound |
|---|---:|---:|---:|---:|
| 2 | 206 | 1553 | 1348 | 1 |
| 3 | 794 | 4462 | 3669 | 1 |
| 4 | 2279 | 10507 | 8229 | 1 |
| 5 | 5425 | 21662 | 16238 | 1 |
| 6 | 11340 | 40578 | 29239 | 1 |

Constants attain the bound. Applying the weighted injectivity lemma identifies the actual reduced analytic symmetry space with the constants.

The uniform statement is an **upper bound** on high rank, not equality for every conceivable potential or base point. That upper bound is precisely what continuation needs: keep the fixed N vectors and use a nonzero full-matrix minor to obtain the rank lower bound on a dense open set. An analytic symmetry on a connected open set then agrees with a constant near a generic point and hence throughout that component. At fixed regular base point, the full-matrix minors are polynomial in the couplings; the same reasoning gives a nonempty Zariski-open parameter set, taking a union of minor-nonvanishing sets if necessary to include the computed specialisations. For nonrational points use rank over ℂ rather than the notation rank_ℚ. No projected-dimension semicontinuity assertion is required.

## 3. Section 3 sign and wording

The revised paragraph immediately before B2 now reads s¹₁,new = s¹₁,old − kV₁. This is the correct sign. With H₀ = T−E and s⁰ = f+kH₀, on H₀ = 0:

    m = Dk,
    X_s⁰ V₁ + mV₁ = X_f V₁ + kDV₁ + (Dk)V₁
                       = X_f V₁ + D(kV₁).

Subtracting kV₁ from the correction removes that extra derivative. Adding it would double the unwanted term. The correction remains in the required coefficient/character class. The revised “τ = 0 may be chosen” is also correct; it does not claim the earlier specific formula must become zero.

The injectivity lemma is explicitly limited to n ≤ 6. The constants-only assertion excludes control rows. Control entries are called upper bounds, and differences of bounds are qualified. These satisfy the wording requests in REVIEW_2. Section 6 also explicitly identifies the decimal energies as the entered specialisations; endorsement of those computations does not identify a finite decimal with an exact physical eigenvalue.

One nonblocking documentation cleanup remains: the introductory docstring of `brute_force.py` still says that every projected count is a characteristic-zero upper bound simply because modular rank is a lower bound. That general statement remains false. It should refer to the slope-1, D = 2n+5 weighted certificate and its separate high-rank proof. The repaired README no longer makes that error.

## 4. Verification record and limits

Fresh checks in this pass, all completed successfully:

    PYTHONDONTWRITEBYTECODE=1 ~/.venvs/sao/bin/python derivations/symmetry_all_orders/codex/review3_checks.py
    PYTHONDONTWRITEBYTECODE=1 ~/.venvs/sao/bin/python derivations/symmetry_all_orders/ckt_degree_bound.py 6
    PYTHONDONTWRITEBYTECODE=1 ~/.venvs/sao/bin/python derivations/symmetry_all_orders/codex/independent_checks.py

The CKT run again gives totals 10, 35, 84, 165, 286, 455 and zero kernel in coordinate degree 2n+1 for all six ranks. The independent symbolic checks again verify the Coulomb primitive, conformal-time identity, shear condition, single-Coulomb control, and eigenvalue identities. I also parsed the saved weighted outputs to check the N equality described above.

Only this review, `review3_checks.py`, and its output were written for this pass, all inside `codex/`; no commit was made. I did not rerun every full Coulomb matrix, the Morales–Ramis calculation, or the degree-6 first-order candidate enumeration. The separate qualifications on Morales–Ramis, coefficients outside 𝔽 at order ≥ 7, arbitrary complex couplings for analytic coefficients, and other masses remain in force. They are not gaps in either verdict stated above.
