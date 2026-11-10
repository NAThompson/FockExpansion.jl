# Dressed Fock series: Ψ = exp(−ρ s(Ω)) Φ

Question: does factoring out the exponential decay, Ψ = e^{−κρ}Φ or Ψ = e^{−ρ s(Ω)}Φ, and
expanding Φ = Σ ρ^k log^p(ρ) φ_kp remove the cancellation of the Fock series at large ρ and
let a truncation fitted at small ρ be used further out?

Short answer: **no, only partially.** Given the constants, dressing lowers the largest term by
a factor 30 (ρ = 1) to 1000 (ρ ≥ 3), but the cancellation still grows like e^{3.6ρ}, for every
exponent tried. Outside the fit region the dressed truncation fails as quickly as the plain one.
The reasons are measured below: the log sectors F_p(ρ) = Σ_k ρ^k ψ_kp are each exponentially
*growing* and cancel against each other, and the free constants of high order are as important
dressed as plain.

Helium, Z = 2, exact E. All chains in Double64 (`DoubleFloats`; `Project.toml` here).

## Recurrence (`dressed.jl`)

With S = ρ s(Ω): ΔΦ − 2∇S·∇Φ + (|∇S|² − ΔS)Φ − (2V/ρ)Φ + 2EΦ = 0, so

    (Λ² − k(k+4))φ_kp = 2(k+2)(p+1)φ_k,p+1 + (p+1)(p+2)φ_k,p+2 − 2Vφ_k−1,p + 2Eφ_k−2,p
        − 2s[(k−1)φ_k−1,p + (p+1)φ_k−1,p+1] − 2∇s·∇φ_k−1,p − (5s − Λ²s)φ_k−1,p
        + (s² + |∇s|²)φ_k−2,p

For constant s = κ this is the standard recurrence with V → V + 5κ/2, E → E + κ²/2 and the
term −2κ[(k−1)φ_k−1,p + (p+1)φ_k−1,p+1]. The gradient pairing is taken from the operator itself,
∇a·∇b = [aΛ²b + bΛ²a − Λ²(ab)]/2, with w·Λ²f = −16(L_X f − f L_Yᵀ) on the chain's grid, so no
metric factor has to be put in by hand. Everything with s acts on lower orders; the Sylvester
solve and the solvability step of `../k4/fock_spectral.jl` are reused unchanged (`dfock`).
Equivalently φ_kp = Σ_j s^j/j! ψ_k−j,p pointwise in Ω (`cauchy`).

## Validation (`validate.jl`; logs `validate_n48.log`, `validate_n64.log`)

| check | n = 48 | n = 64 |
|---|---|---|
| w·Λ²Y_kl = k(k+4) w·Y_kl, k = 2, 4, 6 | 1e-27 | 3e-27 |
| s = −ψ₁₀: Λ²s = 5s + 2V (ΔS = −2V/ρ, Coulomb potential cancels) | 1.5e-27 | 3e-27 |
| s = −ψ₁₀: s² + \|∇s\|² = 2Z² + ½ − Z r̂₁₂·(r̂₁ − r̂₂) | 5e-25 | 1.4e-24 |
| `dfock` with s = 0 vs `sfock`, k ≤ 16 | 5e-31 | 1.4e-30 |
| chain vs Cauchy product, κ = 1, 1.344, 2.41, 3 (free constants of Ψ zero, k ≤ 16) | ≤ 3e-25 | ≤ 2e-27 |
| same, s = −ψ₁₀ = Zσ − ξ/2 | 1.4e-25 | 3e-27 |
| same, s = 2.465σ − 1.121 | 4e-25 | 5e-27 |
| same, s = Z r_< + κ₁ r_> (kink at r₁ = r₂) | **1.5e-4** | **8e-5** |
| toy (no e-e, E = −Z², exact (κ − Zσ)^k/k!), κ = 0, 2, 2√2 | 4e-26, 3e-18, 2e-16 | 8e-26, 1e-18, 2e-16 |
| toy, s = Zσ, free constants 0: max_{k≥1}\|φ_kp\| (exact: Φ = 1) | 1.4e-28 | 4e-29 |

Errors are relative to the size of each order. The dressed chain gets as free constants the
Y_kl projections of the product. The toy numbers for κ > 0 are relative to coefficients that
are themselves 1e-15 of the low orders (absolute error 1e-31).

For s = −ψ₁₀ (Kato factor, S = Z(r₁+r₂) − r₁₂/2):

* The Φ equation has no singular potential, only the bounded |∇S|² ∈ [4.5, 8.5] and the
  first-order term. φ₁₀ = 0 identically (6e-30).
* Logs still start at k = 2: φ₂₁ = ψ₂₁ to 1e-29 (the top log coefficient of each order is
  untouched by any dressing).
* No gain in smoothness in the chain's chart: the Chebyshev tails of ψ_kp and φ_kp are both at
  roundoff (1e-31) for n = 48, k ≤ 16. σ and ξ are analytic in the (X, Y) chart already.
* A kinked s destroys the spectral accuracy, as expected (1e-4, not improving with n). Its
  product series exists pointwise and is included below as a product only.

## Method for the physical state

* `responses.jl`: plain chain, n = 64, K = 48, base solution plus the response to each of the
  168 exchange-symmetric free constants, sampled at 500 angles (the 10×10 set of
  `../radius/fit.jl` and a 20×20 set in the chart coordinates). Every dressed series is the
  pointwise Cauchy product of these, so one chain run serves all exponents.
* Reference: Hylleraas Ω = 14, ζ = (1.6, 6.0), N = 744, E − E_exact = 7e-13. Against Ω = 12 with
  the same and with different exponents (1.35, 5.0) it agrees to 2e-7 to 2e-6 for 0.5 ≤ ρ ≤ 3,
  1.4e-6 at ρ = 4 and 1e-5 to 3e-5 at ρ = 5, 6 (`refcheck.jl`, `refcheck.log`; relative to max|ψ| at each ρ).
* `fits.jl`: the fit of `../radius/fit.jl`, 20 radii on ρ ≤ ρfit, solved in Double64.
* `cancel.jl`: terms from the fitted constants; the sum Φ = e^{ρs}Ψ from the reference.

## Cancellation given the constants (`out500/cancel.log`, `out500/cancel.csv`)

C = max_{k,p,Ω} |φ_kp| ρ^k |log ρ|^p / max_Ω|Φ|. In brackets: k of the largest term; last order
with a term above 1e-16 max|Φ|. Constants from the plain fit K = 48, ρfit = 3, 500 angles.
`*`: the largest term is at the top order, i.e. set by the noisy top constants, not physical.

| exponent | ρ=1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| plain | 1.8e1 (2; 26) | 7.4e2 (5; >48) | 3.3e4 (7; >48) | 1.3e6 (9; >48) | 5.2e7 (11; >48) | 1.6e10* (48; >48) |
| κ=1.0 | 3.2e0 (1; 26) | 1.8e1 (2; >48) | 1.2e2 (4; >48) | 1.4e3 (12; >48) | 5.5e4 (15; >48) | 2.3e8* (48; >48) |
| κ=1.344 | 1.8e0 (1; 27) | 5.5e0 (2; >48) | 3.8e1 (9; >48) | 1.3e3 (13; >48) | 5.2e4 (17; >48) | 9.1e7* (48; >48) |
| κ=1.7 | 9.6e-1 (1; 28) | 1.6e0 (1; >48) | 3.6e1 (10; >48) | 1.3e3 (15; >48) | 5.0e4 (19; >48) | 3.0e7* (48; >48) |
| κ=2.0 | 6.5e-1 (0; 29) | 1.0e0 (8; >48) | 3.5e1 (11; >48) | 1.2e3 (16; >48) | 4.8e4 (20; >48) | 1.5e7* (48; >48) |
| κ=2.41 | 4.3e-1 (0; 30) | 9.6e-1 (9; >48) | 3.3e1 (12; >48) | 1.2e3 (18; >48) | 4.6e4 (23; >48) | 5.8e6* (48; >48) |
| κ=3.0 | 3.4e-1 (1; 32) | 9.0e-1 (10; >48) | 3.2e1 (14; >48) | 1.1e3 (20; >48) | 4.4e4 (26; >48) | 1.8e6 (31; >48) |
| s=−ψ₁₀ | 8.5e-1 (0; 32) | 6.2e0 (9; >48) | 3.9e2 (12; >48) | 2.0e4 (24; >48) | 4.0e6 (27; >48) | 6.2e8 (31; >48) |
| s=Zσ | 5.7e-1 (0; 32) | 3.6e0 (9; >48) | 2.0e2 (13; >48) | 1.0e4 (18; >48) | 1.0e6 (27; >48) | 1.3e8 (32; >48) |
| s=2.465σ−1.121 | 9.0e-1 (0; 31) | 3.8e0 (8; >48) | 2.2e2 (11; >48) | 1.2e4 (17; >48) | 1.5e6 (25; >48) | 4.0e8* (48; >48) |
| s=0.75(−ψ₁₀) | 1.5e0 (0; 30) | 5.3e0 (7; >48) | 3.0e2 (10; >48) | 1.5e4 (14; >48) | 2.5e6 (23; >48) | 1.1e9* (48; >48) |
| s=Z r_< + κ₁ r_> (kink, product only) | 9.0e-1 (0; 31) | 3.8e0 (8; >48) | 2.1e2 (11; >48) | 1.2e4 (17; >48) | 1.5e6 (25; >48) | 4.0e8* (48; >48) |

* ρ ≤ 2: the dressed series with κ ≥ 1.7 has no cancellation (C ≤ 1.6); plain has 18 and 740.
* ρ ≥ 3: C is the same for every κ ≥ 1.344: 35, 1.2e3, 4.8e4 at ρ = 3, 4, 5, a factor 40 per
  unit of ρ, the same slope as plain (also 40). The gain over plain saturates at about 1e3.
* The direction-dependent exponents are worse by this measure (C divides by max_Ω|Φ|, which
  they change). Weighted back to Ψ, max e^{−ρs}·term / max|Ψ|, they are the same as constant
  κ: 34, 1.2e3, 5e4 at ρ = 3, 4, 5 (column `CPsi` of the csv). None is better than a constant.
* The dressed series is not shorter. At ρ = 1 terms reach 1e-16 at k = 26 plain, 29 to 32
  dressed. For ρ ≥ 2 this order is above 48 in every arm and cannot be measured: the fitted
  constants are unreliable there (below).
* Toy model for comparison (exact; last block of `cancel.log`): plain 32, 3e3, 3e5, 4e7, 5e9,
  6e11; κ = 2.41 gives 0.4 to 0.7 at every ρ and terms below 1e-16 by k = 13 to 24; s = Zσ gives
  exactly 1. The toy picture does not carry over to helium.

### Why: the log sectors grow

Write Ψ = Σ_p log^p(ρ) F_p(ρ, Ω), F_p = Σ_k ρ^k ψ_kp. Dressing acts on each F_p separately, and
a series cannot have terms smaller than its sum. Summed over k (K = 48; converged for ρ ≤ 5):

| | ρ=1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| max_{p,Ω} \|F_p\| \|log ρ\|^p / max\|Ψ\| | 1.0 | 7.1 | 3.1e2 | 1.3e4 | 5.8e5 |

The largest is p = 1. |F₁ log ρ| itself is 1.4, 13, 126, 1.3e3 at ρ = 2…5: it grows like
e^{2.3ρ}, close to e^{√(−2E)ρ}, the growth of a generic non-normalisable solution. Ψ, which
decays like e^{−1.5ρ}, is the difference of log sectors that each grow. No factor e^{−ρ s(Ω)}
can change that; it is a factor 44 per unit of ρ and it bounds every dressed variant from
below. (C above is smaller than this row because the Cauchy product spreads each sector over
many orders.)

Summing the logs inside each order first, terms ρ^k Σ_p log^p(ρ) φ_kp (column `Ck`):

| exponent | ρ=1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| plain | 18 | 6.6e2 | 2.4e4 | 8.2e5 | 3.3e7 |
| κ=2.41 | 0.43 | 0.37 | 3.9 | 81 | 2.7e3 |
| κ=3.0 | 0.34 | 0.29 | 3.3 | 72 | 2.4e3 |
| s=−ψ₁₀ | 0.85 | 1.7 | 55 | 3.9e3 | 3.8e5 |

This is the best case: 4 digits better than plain at ρ = 3 to 5, but still a factor 30 per
unit of ρ, and independent of κ above 1.7.

### Sensitivity to the constants

* Six sets of constants were compared (plain K = 32/40/48 with ρfit = 2/2.5/3; κ = 2 fits K = 32
  and 48; s = −ψ₁₀ fit K = 48). C agrees to all printed digits for ρ ≤ 4 in every arm, and at
  ρ = 5 for κ ≥ 2.41 and s = −ψ₁₀. At ρ = 5 plain it ranges from 5e7 to 7e9, and at ρ = 6 from
  1.6e10 to 1e13: there the largest term is the top order and measures the noise of the fit.
  The ρ = 6 column is therefore not a measurement, except κ = 3 (1.8e6 in all six sets).
* max_{p,Ω}|ψ_kp| (ψ₀₀ = 1) agrees between all sets to 3 digits up to k = 26 and within a
  factor 2 up to k ≈ 40 for the K = 48 fits:

  | k | 8 | 16 | 24 | 32 | 40 | 48 |
  |---|---|---|---|---|---|---|
  | free constants zero | 1.2e-1 | 7.7e-5 | 4.2e-9 | 3.9e-14 | 9.7e-20 | 8.0e-26 |
  | fitted (K = 48, ρfit = 3) | 4.4e-2 | 9.5e-8 | 7.3e-15 | 4.9e-23 | 2.4e-27 | 9e-32 to 4e-29 |

  The physical coefficients fall like a^k/k! (exponential type); with the constants zero they
  fall like c^k/(k/2)!. The constants are what makes the series physical: at k = 32 the physical
  coefficient is nine orders of magnitude below the one with the constants zero.
* All six sets are fits to the same reference, so their agreement shows independence of K,
  ρfit and of the truncation used, not independence of the 5e-7 reference error. Nothing here
  is a statement about orders above about 40, or about ρ ≥ 6.

## Extrapolation (`out/`, `out500/`: `fits.log`, `extrap.csv`)

Maximum error relative to max|ψ| at each ρ. `cond`: 2-norm condition number of the
column-normalised fit matrix.

Fit and error at the 100 angles of `../radius/fit.jl` (the format of `../radius/README.md`;
its plain rows are reproduced, slightly lower because the reference is better):

| series | K | ρfit | cond | ρ=0.1 | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 | 3.5 | 4.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 16 | 1.0 | 8.2e0 | 7.3e-6 | 4.4e-7 | 1.3e-6 | 1.9e-4 | 4.1e-2 | 3.4e0 | 1.5e2 | 4.0e3 | 7.8e4 |
| κ=2.0 | 16 | 1.0 | 8.1e0 | 7.3e-6 | 4.4e-7 | 1.3e-6 | 2.5e-4 | 2.2e-2 | 6.9e-1 | 1.1e1 | 1.1e2 | 7.8e2 |
| κ=3.0 | 16 | 1.0 | 8.0e0 | 7.3e-6 | 4.8e-7 | 2.2e-6 | 1.8e-3 | 1.0e-1 | 2.0e0 | 1.9e1 | 1.2e2 | 5.1e2 |
| s=−ψ₁₀ | 16 | 1.0 | 9.1e0 | 7.3e-6 | 4.5e-7 | 1.3e-6 | 4.3e-4 | 3.3e-2 | 8.5e-1 | 1.2e1 | 1.1e2 | 8.0e2 |
| plain | 24 | 1.5 | 1.0e2 | 7.2e-6 | 4.9e-7 | 4.0e-7 | 1.6e-6 | 2.8e-3 | 1.4e0 | 2.5e2 | 2.2e4 | 1.2e6 |
| κ=2.0 | 24 | 1.5 | 1.1e2 | 7.2e-6 | 4.9e-7 | 4.0e-7 | 1.6e-6 | 1.2e-3 | 2.5e-1 | 1.8e1 | 6.1e2 | 1.2e4 |
| κ=3.0 | 24 | 1.5 | 1.3e2 | 7.2e-6 | 4.9e-7 | 4.0e-7 | 1.6e-6 | 6.2e-4 | 8.1e-2 | 3.5e0 | 7.3e1 | 9.1e2 |
| s=−ψ₁₀ | 24 | 1.5 | 1.2e2 | 7.2e-6 | 4.9e-7 | 4.0e-7 | 1.6e-6 | 1.8e-3 | 5.3e-1 | 5.9e1 | 2.8e3 | 7.6e4 |
| plain | 32 | 1.5 | 6.4e2 | 7.2e-6 | 4.9e-7 | 4.5e-7 | 5.8e-7 | 8.5e-2 | 3.0e2 | 2.4e5 | 7.6e7 | 1.2e10 |
| κ=2.0 | 32 | 1.5 | 1.3e3 | 7.2e-6 | 4.9e-7 | 4.6e-7 | 5.9e-7 | 3.3e-2 | 5.5e1 | 1.9e4 | 2.4e6 | 1.5e8 |
| κ=3.0 | 32 | 1.5 | 1.8e3 | 7.2e-6 | 4.9e-7 | 4.6e-7 | 6.0e-7 | 1.7e-2 | 1.8e1 | 4.0e3 | 3.1e5 | 1.2e7 |
| s=−ψ₁₀ | 32 | 1.5 | 1.1e3 | 7.2e-6 | 4.9e-7 | 4.5e-7 | 9.4e-7 | 5.2e-2 | 8.4e1 | 2.9e4 | 3.6e6 | 2.3e8 |
| plain | 32 | 2.0 | 7.0e2 | 7.1e-6 | 5.8e-7 | 5.8e-7 | 6.8e-7 | 7.8e-7 | 1.6e-2 | 1.7e1 | 5.6e3 | 9.1e5 |
| κ=2.0 | 32 | 2.0 | 1.8e3 | 7.1e-6 | 5.8e-7 | 5.7e-7 | 7.0e-7 | 8.9e-7 | 4.5e-3 | 2.2e0 | 3.2e2 | 2.2e4 |
| κ=3.0 | 32 | 2.0 | 2.5e3 | 7.1e-6 | 5.8e-7 | 5.7e-7 | 7.1e-7 | 9.6e-7 | 3.0e-3 | 6.5e-1 | 5.7e1 | 2.4e3 |
| s=−ψ₁₀ | 32 | 2.0 | 1.3e3 | 7.1e-6 | 5.8e-7 | 5.8e-7 | 6.7e-7 | 1.5e-6 | 9.2e-3 | 4.5e0 | 6.5e2 | 4.5e4 |

With 100 angles and K ≥ 32 the fit is under-sampled in angle: for the plain K = 32, ρfit = 2 row
the error at ρ = 2 is 8e-7 on the fit angles and 3e-5 on all 500 (K = 48, ρfit = 3: 8e-8 and
8e-2 at ρ = 3). Fit and error on all 500 angles:

| series | K | ρfit | cond | ρ=0.1 | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 | 3.5 | 4.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 16 | 1.0 | 3.6e0 | 7.8e-6 | 4.4e-7 | 1.2e-7 | 1.0e-4 | 2.6e-2 | 2.2e0 | 9.2e1 | 2.4e3 | 4.7e4 |
| κ=2.0 | 16 | 1.0 | 3.6e0 | 7.8e-6 | 4.4e-7 | 1.3e-7 | 1.7e-4 | 1.6e-2 | 5.0e-1 | 7.7e0 | 7.5e1 | 5.2e2 |
| κ=3.0 | 16 | 1.0 | 3.6e0 | 7.8e-6 | 4.4e-7 | 1.9e-6 | 1.7e-3 | 8.9e-2 | 1.7e0 | 1.6e1 | 9.3e1 | 3.9e2 |
| s=−ψ₁₀ | 16 | 1.0 | 4.2e0 | 7.8e-6 | 4.4e-7 | 4.5e-7 | 3.7e-4 | 2.8e-2 | 6.9e-1 | 8.8e0 | 8.1e1 | 5.4e2 |
| plain | 24 | 1.5 | 5.9e0 | 7.9e-6 | 5.6e-7 | 2.0e-7 | 2.6e-7 | 1.2e-4 | 5.3e-2 | 8.8e0 | 7.5e2 | 3.9e4 |
| κ=2.0 | 24 | 1.5 | 5.9e0 | 7.9e-6 | 5.6e-7 | 2.0e-7 | 2.6e-7 | 4.5e-5 | 6.8e-3 | 4.1e-1 | 1.3e1 | 2.4e2 |
| κ=3.0 | 24 | 1.5 | 5.9e0 | 7.9e-6 | 5.6e-7 | 2.0e-7 | 3.3e-7 | 2.7e-4 | 3.1e-2 | 1.3e0 | 2.5e1 | 3.0e2 |
| s=−ψ₁₀ | 24 | 1.5 | 6.3e0 | 7.9e-6 | 5.6e-7 | 2.0e-7 | 2.6e-7 | 1.2e-4 | 2.6e-2 | 2.0e0 | 7.9e1 | 1.9e3 |
| plain | 32 | 1.5 | 7.8e0 | 7.9e-6 | 5.6e-7 | 2.0e-7 | 2.6e-7 | 2.6e-3 | 6.6e0 | 4.8e3 | 1.4e6 | 2.1e8 |
| κ=2.0 | 32 | 1.5 | 7.9e0 | 7.9e-6 | 5.6e-7 | 2.0e-7 | 2.6e-7 | 1.0e-3 | 9.6e-1 | 2.5e2 | 2.7e4 | 1.5e6 |
| κ=3.0 | 32 | 1.5 | 8.0e0 | 7.9e-6 | 5.6e-7 | 2.0e-7 | 2.6e-7 | 6.3e-4 | 3.7e-1 | 5.8e1 | 3.8e3 | 1.3e5 |
| s=−ψ₁₀ | 32 | 1.5 | 8.8e0 | 7.9e-6 | 5.6e-7 | 2.0e-7 | 2.5e-7 | 1.3e-3 | 1.5e0 | 4.7e2 | 6.1e4 | 4.2e6 |
| plain | 32 | 2.0 | 1.7e1 | 8.0e-6 | 6.6e-7 | 3.3e-7 | 2.0e-7 | 4.5e-7 | 7.0e-4 | 5.1e-1 | 1.5e2 | 2.2e4 |
| κ=2.0 | 32 | 2.0 | 1.7e1 | 8.0e-6 | 6.6e-7 | 3.3e-7 | 2.0e-7 | 4.5e-7 | 2.7e-4 | 7.3e-2 | 7.9e0 | 4.4e2 |
| κ=3.0 | 32 | 2.0 | 1.7e1 | 8.0e-6 | 6.6e-7 | 3.3e-7 | 2.0e-7 | 4.6e-7 | 1.7e-4 | 2.7e-2 | 1.8e0 | 6.1e1 |
| s=−ψ₁₀ | 32 | 2.0 | 1.7e1 | 8.0e-6 | 6.6e-7 | 3.3e-7 | 2.0e-7 | 4.2e-7 | 3.5e-4 | 1.2e-1 | 1.5e1 | 1.0e3 |
| plain | 48 | 3.0 | 1.2e3 | 8.0e-6 | 7.3e-7 | 4.2e-7 | 4.1e-7 | 3.4e-7 | 3.1e-7 | 1.0e-6 | 2.3e-3 | 3.0e0 |
| κ=2.0 | 48 | 3.0 | 1.1e3 | 8.0e-6 | 7.3e-7 | 4.2e-7 | 4.1e-7 | 3.4e-7 | 3.1e-7 | 1.0e-6 | 2.0e-3 | 7.5e-1 |
| κ=3.0 | 48 | 3.0 | 1.1e3 | 8.0e-6 | 7.3e-7 | 4.2e-7 | 4.1e-7 | 3.3e-7 | 3.1e-7 | 1.0e-6 | 1.5e-3 | 4.0e-1 |
| s=−ψ₁₀ | 48 | 3.0 | 1.2e3 | 8.0e-6 | 7.3e-7 | 4.2e-7 | 4.0e-7 | 3.3e-7 | 3.1e-7 | 1.0e-6 | 1.6e-3 | 8.0e-1 |

* The dressed truncation does not stay accurate outside the fit region. In every row the error
  rises by about three orders of magnitude within 0.5 of ρfit, dressed or not.
* The dressed error is smaller by about e^{−κ(ρ−ρfit)} (K = 32, ρfit = 2, ρ = 4: 2.2e4 plain, 61
  for κ = 3; e⁶ = 400). That is the envelope damping the same wrong polynomial, not a better
  extrapolation; a larger κ always looks better by this measure. s = −ψ₁₀ behaves like κ ≈ 1.5 to 2.
* Inside the fit region all series are identical to the accuracy of the reference.
* Conditioning is the same plain and dressed (within a factor 2 to 5 with 100 angles, within 10%
  with 500), and it is small (≤ 1e3 with 500 angles). Float64 and Double64 solves agree. The
  failure outside the fit region is not ill-conditioning.
* Other exponents (κ = 1.0 to 2.41, 2.465σ − 1.121, the kink) are in the csv files and lie
  between the rows shown.

### Do the dressed free constants become unimportant? (`lowfit.jl`, `out/lowfit.log`)

If dressing moved the physics into the driven part, the dressed free constants of high order
could be set to zero. Dressed chains (n = 48) were run to order K with dressed free constants
b_kl kept only for k ≤ kc. Residual of the fit on ρ ≤ 2 (500 angles):

| kc | K | plain | κ=2.0 | κ=2.41 | s=−ψ₁₀ | s=Zσ |
|---|---|---|---|---|---|---|
| 12 | 16 | 4e-4 | 7e-4 | 1e-3 | 3e-4 | 6e-4 |
| 12 | 40 | 2e-4 | 2e-3 | 5e-3 | 3e-3 | 3e-2 |
| 16 | 16 | 4e-4 | 9e-5 | 2e-4 | 2e-4 | 4e-4 |
| 16 | 40 | 3e-6 | 6e-5 | 2e-4 | 6e-5 | 3e-4 |

Running the chain further without the higher constants makes the dressed series worse, and
worse than plain. The dressed constants of order above kc are not small. Outside the fit
region these fits fail like all the others.

## Figure

`dressed.png` (`plot.jl`; transparent background, light ink). Left: C against ρ for the
constant-κ series, s = −ψ₁₀ and s = 2.465σ − 1.121, with the log-sector floor; points whose
largest term sits above k = 40 are left out. Right: extrapolation error for K = 32, ρfit = 2
(500 angles).

## Reading

* The toy model misleads. Without e-e repulsion there are no logarithms and one exponent
  fixes everything. In helium the decaying Ψ is a difference of log sectors that each grow like
  e^{+2.3ρ}, so a factor in front of the series cannot remove the cancellation; it only removes
  the part that comes from e^{−Zσρ}, about three digits.
* What dressing does give: no cancellation for ρ ≤ 2 (84% of the probability), and three to
  four digits fewer lost at ρ = 3 to 5. At a fixed number of digits that is about two units of
  ρ further (a gain of 1e3 at a slope of 40 per unit), if the constants are known.
* It does not help with the real obstacle, which is the constants. The truncation outside the
  fit region, the conditioning, the number of orders needed and the size of the high-order
  constants are all unchanged or worse.
* The direction-dependent exponents, including the Kato factor that removes the Coulomb
  singularity from the equation, give nothing beyond a constant κ ≈ 2 to 3 here.
* To carry the expansion to larger ρ, the logarithms have to be dealt with, not the exponential:
  the measured floor is the non-normalisable growth of the log sectors.

## Reproduce

    julia --project=. validate.jl 48 16
    julia -t 8 --project=. responses.jl 64 48 resp.jls            # 15 min, 850 MB
    julia -t 4 reference.jl 14 1.6 6.0 hyl.jls                    # 3 min
    julia -t 4 --project=. refcheck.jl resp.jls hyl.jls hyl_12.jls hyl_12b.jls
    julia -t 8 --project=. fits.jl resp.jls hyl.jls out            # 100 fit angles
    julia -t 8 --project=. fits.jl resp.jls hyl.jls out500 500
    julia -t 8 --project=. cancel.jl resp.jls hyl.jls out500
    julia -t 4 --project=. responses.jl 48 40 low_arm.jls "s=-ψ10" 16   # per arm, then lowfit.jl
    julia --project=../../examples plot.jl out500 "plain K48 rhofit3.0 d64" 32 2.0 dressed.png
