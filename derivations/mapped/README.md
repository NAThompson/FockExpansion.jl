# Conformally mapped Fock series (Sundman's step 3)

Z = 2, singlet S ground state, E_ref = −2.903724377034120. Question: after re-expanding the
Fock series in a bounded variable that puts ρ = ∞ on the unit circle, does it reach large ρ
in practice, and can the behaviour at x → 1 fix the free constants a_kl and E without a
shell and without an outer solver?

![cancellation, convergence, coefficients, energy](mapped.png)

(a) largest term over sum, (b) error of partial sums, (c) mapped coefficients, all on the ray
r2/r1 = tan 0.3, θ12 = 1.1; (d) energy from the decay condition against the number of constants.

## Verdict

* **The map suggested in the task (centre ρ = 0, x = ρ/(ρ + c), logarithms kept) fails**, for
  the reason `../dressed` failed: ρ = 0 is a logarithmic branch point, the series is a sum of
  log sectors, and each sector sum e^{κρ}F_p(ρ) is the same function in any variable. It
  grows like e^{(κ+2.3)ρ}, so the mapped coefficients grow and the sectors still cancel like
  e^{3.6ρ}. With N = K = 80 terms it is worse than the plain series at every ρ.
* **The map that is Sundman's analogue works: centre at a regular point, x = (ρ − c)/(ρ + c)**
  (map B). Along a ray, Ψ is analytic in Re ρ > 0 (the strip |Im ln ρ| < π/2; this is complex
  scaling), so g = e^{sρ}(1 − x)^γ Ψ = Σ b_n x^n is an ordinary Taylor series, without
  logarithms, converging on all of 0 < ρ < ∞. Measured: no cancellation (largest term / sum
  0.4–1.1 from ρ = 1 to 28), Ψ reproduced to 1e-8 at ρ ≤ 6, 1e-6 at 12, 1e-5…1e-4 at 20–28
  (where Ψ ≈ 1e-17…1e-30), with 40–80 coefficients per ray. Beyond ρ ≈ 8 this is more
  accurate than any reference available here.
* **Yes, it fixes the constants and E on its own.** Every regular solution other than the
  bound state has map-B coefficients growing like exp(2√(2can)); requiring the coefficients
  in a window of n to be small is a linear least-squares problem for the a_kl and a
  one-dimensional minimisation in E. Result, with nothing but the Fock chains:
  **E − E_ref = −1e-10 with 80 constants, +1e-11 with 99, |E − E_ref| ≤ 1e-12 with 120**
  (best window +1.2e-14; scatter over windows, node subsets and prefactors 5e-13), and
  a21 = 0.47674787899688(1). The shell matching with the close-coupling outer function gave
  +8.8e-10 raw and 1e-11 extrapolated with 80 constants.
* **Limits.** The physical coefficients decay only algebraically (about n^{-3/4}, oscillating
  in √n), not like e^{-c√n}: components of Ψ with other exponents (closed channels,
  exchange) are bounded but oscillatory on the boundary of the half plane. The coefficients
  are obtained by re-expanding the truncated Fock series, and each b_n is a sum with
  cancellation exp(2√(2can)); only c·n ≲ 25 (matched constants), 30 (80 constants), 45
  (120 constants) is usable in Double64 with these constants.

## Two maps

Everything is done ray by ray: fixed direction (φ, θ12), r1 = ρ cos φ ≥ r2 = ρ sin φ.

**A, centre ρ = 0** (`origin.jl`). x = ρ/(ρ + c), e^{κρ}Ψ = Σ_p ln^p ρ Σ_n d_pn x^n. d_pn
involves ψ_kp with k ≤ n only, so it is an exact, triangular re-expansion. I did not solve a
recurrence in x: because Σ_n d_pn x^n = e^{κρ}F_p(ρ) with F_p = Σ_k ρ^k ψ_kp identically, a
recurrence in x would return the same numbers (the mapped recurrence is five-term and has the
same resonances and constants; not implemented).

**B, centre ρ = c** (`mapped.jl`, `series.jl`). x = (ρ − c)/(ρ + c) maps Re ρ > 0 on the unit
disk, ρ = 0 → x = −1, ρ = ∞ → x = +1; ρ/c = (1 + x)/(1 − x), ln ρ = ln c + ln(1 + x) − ln(1 − x).
The coefficients are

    u_n = Σ_{k ≤ K, p} ψ_kp(Ω) [x^n](ρ^k ln^p ρ),     b = e^{sc} · u ⊛ exp(2sc x/(1−x)) ⊛ (1−x)^γ.

This too is a re-expansion (of infinitely many orders k into each n; no recurrence in x
exists short of the Cauchy–Kovalevskaya series, which needs Λ² applied n/2 times). What it
can and cannot deliver was measured by scaling, below. The table [x^n](ρ^k ln^p ρ) is exact
(256–400 bit); chains are Double64.

Prefactor: s(φ) = κ₁ cos φ + Z sin φ (the 1s channel, e^{−κ₁ r> − Z r<}), κ₁ = 1.3444 at the
nominal E = −2.9037, and γ = (Z − 1)/κ₁ − 1 = −0.2562 in every direction. Measured
(`out_selfcheck.txt`): with these g tends to a constant for φ ≤ 0.3 (0.946 → 0.944 from ρ = 20
to 28 at φ = 0.05; d ln g/d ln ρ = −0.01…−0.03 between ρ = 12 and 28), and has a residual
power on r1 = r2 that depends on θ12: +0.18 (θ12 = 3.0), +0.14 (1.1), −0.10 (0.3).

## 1. Convergence and cancellation

Constants: the matched function of `../local_energy` (l ≤ 40; 80 constants; K = 80), and the
decay fit of section 3 (120 constants; K = 96). References: plain Fock sum for ρ ≤ 3,
close-coupling outer function beyond, Hylleraas 504 terms (one global scale).

Largest term over sum, ray φ = 0.3, θ12 = 1.1 (`out_origin.txt`, `data/fig_rho.csv`):

| ρ | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 12 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| plain | 16 | 6.5e2 | 3.9e4 | 3.1e6 | 2.5e8 | 1.9e10 | 9e13 | | |
| dressed κ = 2.41 (ρ^k kept) | 0.7 | 0.9 | 33 | 1.2e3 | 7e4 | 9e6 | 3e11 | | |
| log sectors (any map) | 1.0 | 7.0 | 2.7e2 | 8.5e3 | (5e5) | (1e8) | | | |
| map A, c = 1, κ = 2.41, n ≤ 80 | 0.7 | 0.4 | 6.2 | 1.6e2 | 2.5e3 | 1.5e4 | 1e5 | | |
| map B, c = ½, s(φ), γ | 0.96 | 0.94 | 0.94 | 0.95 | 0.95 | 0.96 | 0.97 | 0.97 | 0.98 |

(bracketed: K = 80 no longer converged. Map A is below the sector floor at ρ ≥ 5 only because
80 terms have not reached its largest terms; its partial sums are wrong there.) On the other
rays map B gives 0.4–1.1 everywhere.

Relative error of partial sums, same ray (`out_origin.txt`, `out_series_*.txt`):

| ρ | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 12 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| plain, K = 80 | 3e-31 | 2e-29 | 2e-27 | 1.2e-3 | 12 | 4e4 | | | |
| A, c = 3, κ = 0, N = 80 | 3e-31 | 2e-16 | 8e-8 | 2.5e-2 | 2.5e2 | | | | |
| A, c = 1, κ = 2.41, N = 80 | 4e-14 | 5e-4 | 5.0 | 7e2 | | | | | |
| B, matched, c = ½, N = 50 | 4e-27 | 8e-14 | 1.5e-8 | 1.2e-8 | 4e-8 | 3e-8 | 7e-6 | 1e-4 | 1.2e-3 |
| B, decay fit, c = ½, N = 80 | 8e-32 | 7e-21 | 2e-15 | 2.1e-8 | 2.5e-8 | 7e-9 | 7.0e-6 | 5.2e-5 | 3.3e-4 |
| B, decay fit, c = 1, N = 40 | 8e-32 | 1e-22 | 5e-15 | 2.1e-8 | 2.5e-8 | 9e-9 | 7.0e-6 | 5.2e-5 | 3.2e-4 |
| outer function vs Hylleraas | | | 8e-7 | 2e-6 | 2e-6 | 7e-6 | 4e-4 | 0.1 | 1 |

From ρ = 4 on the map-B rows are the error of the reference, not of the series: two maps
agree with each other far better than with the outer function. Internal agreement of the
decay-fitted function, (c = ½, N = 80) against (c = 1, N = 40), range over the 8 rays
(`out_selfcheck.txt`):

| ρ | 3 | 4 | 6 | 8 | 12 | 16 | 20 | 28 |
|---|---|---|---|---|---|---|---|---|
| | 1e-15…3e-14 | 2e-12…2e-11 | 2e-9…1e-8 | 4e-8…3e-7 | 6e-7…8e-6 | 2e-6…4e-5 | 6e-6…1e-4 | 2e-5…3e-4 |

Against the outer function at ρ = 20: 5e-5 … 1.2e-3 where one electron is inside
(φ ≤ 0.3), 0.3 % at φ = 0.6 and 1.6–2.4 % on r1 = r2, where the outer function is known to be
poor (`../local_energy`). On r1 = r2 at ρ = 4 the mapped series agrees with Hylleraas to
1.4e-6 and 3e-7 while the outer function is off by 1.4e-5 (no e–e cusp).

What the re-expansion can deliver (scaling; `out_series_matched.txt`, `out_series_fit.txt`):

* Truncation K: |b_n(K) − b_n(K − 10)| ≤ 1e-28 for c = ½, n ≤ 64 (K = 80); 1e-12 at c = 1,
  n = 50; 2e-2 at c = 2, n = 30. Not the limit for c ≤ 1.
* Angular grid 96 / 128 / 160: ≤ 4e-18 (c = ½, n ≤ 64). Not the limit.
* Constants are the limit. Changing the matched constants from l ≤ 40 to l ≤ 32 (a21 moves by
  3.5e-11) changes b_n by 1e-8 at c·n = 5, 1e-5…1e-3 at c·n = 20–25, and by more than b_n
  itself beyond c·n ≈ 27. With the decay-fitted constants (k ≤ 40) the coefficients stay at the
  1e-3 level up to c·n ≈ 45 (c = ½: all n ≤ 80; c = 1: n ≤ 42; c = 2: n ≤ 18).
* Reach: the truncation error at ρ is about |b_N| x^N/(1 − x) with |b_N| ≈ 1e-3, so with
  c·N ≈ 40, ρ = 20 gets 1e-4 and ρ = 6 gets 1e-8, as observed. No acceleration was tried.

## 2. Coefficient asymptotics

* Map A: growing. max_p|d_pn| = 1.7e2, 4e4, 2.8e6, 1.1e8, 3e9, 7e10, 1.2e12, 1.7e13 at
  n = 10…80 (c = 1, κ = 4), with d_0n ≈ −d_1n (2.4e4 / −4.0e4 at n = 20, 1.7e13 / −1.3e13 at
  n = 80): the sector cancellation is visible in the coefficients themselves.
* Map B, physical solution: neither geometric nor e^{−c√n}. |b_n| ≈ 3e-2 n^{−3/4} with sign
  changes spaced evenly in √n, flat at 1e-3…1e-2 between n = 20 and 80 (panel c).
* Map B, any other regular solution: growth exp(2√(2can)). Measured from the sensitivity S of
  the fit to E: d ln S/d√n = 3.9, 3.9, 4.0, 4.1 for c = 1, i.e. a = 2.0; predicted
  a = 2κ₁ cos φ = 1.9…2.7 (∂_EΨ grows like e^{+κ₁ r>}). S depends on c·n only (2.1e8, 2.9e8,
  5.6e8 at c·n = 40 for c = ½, 1, 2). So c is immaterial; ½ ≤ c ≤ 1.5 was used.
* The origin contributes (−1)^{n+1}(c²/2)ψ₂₁·4/n³ from ρ² ln ρ at x = −1 (inferred from the
  singularity; 1e-5 at n = 30, below the Laguerre-type tail and not isolated).
* Prefactor: s(φ) is much better than a scalar. In the decay fit (120 constants) the
  scalar κ₁ gives R/S 5–15 times larger, a condition number 15–20 times larger and E errors
  +1.8e-11…+2.6e-10 where s(φ) gives 1e-14…1.3e-11. No prefactor (s = 0) is useless
  (E error 1e-5 and worse at stage 1). The power γ matters little (E moves by ≤ 2e-11).

## 3. Constants and energy from the decay condition (`coeffs.jl`, `decay.jl`, `fit.jl`, `best.jl`)

For each chain (Φ₀ and each response Φ_kl) the u_n are accumulated order by order at 295
angular nodes (the half of a 24 × 24 Gauss–Legendre grid in (X, Y), as in `../matching`) for
c = ½, 1, 1.5, 2. With rows (node, n ∈ window) weighted by √W,

    R(E) = min_a ‖b₀(E) + Σ a_kl b_kl(E)‖,     E* = argmin R(E),

and S from R² = R₀² + S²(E − E*)². R₀ is not zero (the physical coefficients are 1e-3…1e-2),
so R₀/S is an internal bound on the bias of E*.

Energies of the chains: stage 1 at −2.9037 ± 4e-3 (the centre used in `../matching`), then
±2e-6 around the stage-1 minimum, then ±2e-9 around the stage-2 minimum; quadratic (linear in
the last stage) interpolation of the matrices in E. E_ref was used for the columns
"E* − E_ref" only. At stage 1 the interpolation error dominates all sensitive windows (E*
sticks to the nodes); from stage 2 on E* is unchanged by narrowing (−2.056e-10 at stages 2,
3 and 4 for c = 1, n = 20–30, 80 constants).

Window chosen without reference: among all c and windows n1…n1+10 with R(E*) < 1 (unresolved
constants show as R ≫ 1) and the minimum inside the bracket, the largest S (`out_best.txt`):

| constants (k ≤) | c, window | E* − E_ref | R₀ | S | R₀/S | a21 − 0.47674787900 | cond |
|---|---|---|---|---|---|---|---|
| 15 (12) | none with R < 1 | | | | | | |
| 24 (16) | ½, 10–20 | −8.4e-6 | 0.17 | 1.4e3 | 1.2e-4 | −2.5e-7 | 7 |
| 35 (20) | ½, 20–30 | +6.0e-7 | 0.12 | 1.7e4 | 7e-6 | +1.3e-9 | 21 |
| 48 (24) | 1, 10–20 | −6.3e-9 | 0.23 | 2.3e5 | 1e-6 | −6.9e-11 | 92 |
| 63 (28) | ½, 50–60 | −3.8e-10 | 0.65 | 7.3e6 | 9e-8 | −5.8e-12 | 5e2 |
| 80 (32) | 1.5, 10–20 | −1.0e-10 | 0.28 | 1.5e7 | 1.9e-8 | −4.0e-12 | 1.4e3 |
| 80 (32), stage 4 data | ½, 60–70 | +7.0e-11 | 0.07 | 4.1e7 | 1.8e-9 | −2.7e-12 | 1.4e3 |
| 99 (36) | 1, 30–40 | +1.1e-11 | 0.11 | 2.9e8 | 3.6e-10 | −3.05e-12 | 5.6e3 |
| 120 (40) | 1, 40–50 | +1.2e-14 | 0.25 | 5.9e9 | 4.2e-11 | −3.12e-12 | 4.0e4 |

cond: 2-norm condition number of the response matrix with unit columns. Stages 1–3: n = 96,
K = 72, k ≤ 32; stage 4: n = 112, K = 80, k ≤ 40.

Robustness at 120 constants (`out_fit_st4_robust.txt`), E* − E_ref:

| | c = 1, 40–50 | c = 1.5, 20–30 | c = 1, 30–40 | c = ½, 70–80 | c = 2, 10–20 |
|---|---|---|---|---|---|
| reference setting | +1.2e-14 | +6.2e-13 | +1.1e-11 | +1.3e-11 | +5.4e-12 |
| γ = 0 | −5.3e-13 | −2.1e-12 | −5.9e-12 | −4.6e-12 | −5.3e-12 |
| scalar s = κ₁ | +1.8e-11 | +9.3e-11 | +1.3e-10 | +2.6e-10 | +5.8e-11 |
| K = 70 | same | same | same | same | same |
| odd / even nodes only | −1e-14 / −1.7e-13 | +6.3e-13 / +3.3e-13 | +1.1e-11 / +1.1e-11 | +1.3e-11 / +1.2e-11 | +5.7e-12 / +4.5e-12 |
| half windows | +3.4e-13 / −8.5e-14 | +2.2e-11 / +5.2e-13 | +5.8e-11 / +1.1e-11 | +2.9e-11 / +9.3e-12 | −7.4e-11 / +5.9e-12 |
| k ≤ 36 | +9.8e-11 (R = 122) | +1.1e-10 (R = 39) | +1.1e-11 | +1.2e-11 | +2.7e-10 (R = 24) |
| R₀/S | 4e-11 | 9e-11 | 3.5e-10 | 2.3e-10 | 4.3e-10 |

* The error is always below R₀/S, by a factor 10–200 (both tables); +1.2e-14 is partly luck.
  From the two most sensitive windows I claim |E − E_ref| ≤ 1e-12, E = −2.9037243770341(5).
* a21 = 0.47674787899688 in every row with R₀/S ≤ 1e-10 (spread 1e-14), 0.4767478789969(1)
  over all rows with s(φ). The reference 0.47674787900 has 11 digits; the matched value
  (l ≤ 40) was 0.4767478790.
* Constants: against the matched ones (l ≤ 40), relative differences 2.4e-10 (k ≤ 4), 9e-10
  (k ≤ 8), 1.3e-7 (k ≤ 16), 5e-4 (k ≤ 24). The same numbers at 80, 99 and 120 constants, so
  they measure the matched constants.
* Too few constants fail the way the shell does: the terms kept cannot be made to decay and R
  jumps by orders (c = 1, 20–30: R = 4.7e5, 3.1e3, 7.8, 0.14 for k ≤ 20, 24, 28, 32).
  Each four orders of k gain a factor 10–100 in E.

Against the shell matching:

| | shell ρ0 = 3 + outer solver | decay condition |
|---|---|---|
| outside information | close-coupling solution to ρ = 400 (or Hylleraas data) | none |
| constants | 80 (k ≤ 32) | 80 / 99 / 120 |
| E − E_ref | +8.8e-10 raw (l ≤ 40), 1e-11 extrapolated; 3e-9 with Hylleraas data | −1e-10 / +1e-11 / ≤ 1e-12 |
| a21 | ±5e-11 | ±1e-13 |
| conditioning (unit columns) | 2e2 (ρ0 = 3), 3e4 (ρ0 = 4) | 1.4e3 / 5.6e3 / 4e4 |
| cost | 486 chains + outer propagation | 3 stages × 243 chains (4 min each, 8 threads), 242 for k ≤ 40 (9 min) |

## 4. Exchange and closed channels

* They do not obstruct convergence of a scalar map in ρ: on each ray the half plane is free of
  singularities. They set the rate. A component of Ψ decaying with exponent s + Δ is e^{−Δρ}
  in g, bounded in Re ρ > 0 but oscillating on its boundary, and gives coefficients
  ∝ n^{−3/4} cos(2√(2cΔn) + phase). That is the measured tail.
* Measured Δ (`tailfit.jl`, `out_tailfit_*.txt`; one exponent fitted to n = 20…80 at c = ½ on
  each of 295 nodes; the fit leaves 8–30 % of the tail, so this is a low-resolution number):
  Δ = 0.84–0.96 for φ < 0.2, 0.4–0.7 at φ ≈ 0.3, 0.2–0.4 at φ ≈ 0.5, 0.10–0.16 at φ ≈ 0.75.
  Closed n = 2 channel, (κ₂ − κ₁) cos φ − (Z/2) sin φ: 0.84 → −0.11; exchanged 1s term,
  (Z − κ₁)(cos φ − sin φ): 0.66 → 0. The data are nearer the closed channel (rms deviation
  0.08–0.10 against 0.11–0.16) but do not separate the two, nor n = 2 from n = 3.
* On r1 = r2 the n = 2 exponent would be smaller than the 1s one (2.256 against 2.365). A
  growing e^{+0.11ρ} in g is not seen up to ρ = 28: g varies like a power there (above).
* The direction dependence that matters is in the prefactor, and a ray-wise series takes it
  for free: s(φ) has a kink at r1 = r2, which ruined the dressed chain but is harmless here.
* Inferred, not tested: a map of r> alone at fixed r< is the 1/r> outer expansion, which
  diverges; a map in both r1 and r2 would need the function on a two-dimensional complex
  domain. The cheaper generalisation is a second exponential family on the same scalar map,
  Ψ = e^{−s₁ρ}g₁(x) + e^{−s₂ρ}g₂(x), which should remove the n^{−3/4} tail.

## Measured and inferred

Measured: all tables; no cancellation in map B; the growth law of unphysical solutions; the
algebraic tail; E, a21 and their spread; the K, grid and constants scaling. Inferred: that
the limit c·n ≈ 45 at 120 constants is set by the unresolved constants k > 40 (from the jump
of R with k; roundoff would allow c·n ≈ 100 in Double64); that the map-B function is accurate
to the internal agreement quoted at ρ > 8 (no better reference exists here); the Laguerre
reading of the tail; the claim ≤ 1e-12 rests on E_ref and on two windows.

## What did not work, and caveats

* Map A, any c and κ (section 1). The ln x / ln(1 − x) variant was not run: its sectors are
  ∂_L^qΨ evaluated at L = ln(ρ + c), which differ from the growing sectors by O(c/ρ).
* Minimising raw coefficients with a scalar or no prefactor (section 2).
* Wide energy bracket: quadratic interpolation over ±4e-3 leaves errors of 1e-5…1e-3 in E for
  the sensitive windows. Nested stages are needed, or exact E-derivative chains.
* Stage 3 (±2e-9) is narrower than the minimum of the less sensitive windows; those rows sit
  at the bracket edge ("!" in `out_fit_st3.txt`) and are not results.
* The fit to exchange / closed-channel exponents is suggestive only.
* Ground state only. k ≤ 40 was run on one grid (n = 112) and at two energies.
* `out_fit_st1.txt` has an older column layout (no γ column, "Rfac min" instead of cond).

## Next

1. Model the tail (second exponential family, or project the Laguerre sequences out of the
   residual): lowers R₀, which is what bounds E now.
2. k ≤ 48 and BigFloat chains: does 1e-14 hold, and does the usable c·n keep growing by 7–8 per
   four orders?
3. 2¹S and the triplet, where κ₁ is small and the shell method needed the far zone.
4. Use the mapped function as the outer function in the local-energy study: it has the cusps
   and no shell.
5. The recurrence in x for map A is not worth doing; a direct scheme for map B (E-derivative
   chains, or solving for the b_n as unknowns with the Fock data as boundary condition at
   x = −1) might remove the exp(2√(2can)) cancellation.

## Files

| file | purpose |
|---|---|
| `mapped.jl` | series arithmetic, table of [x^n](ρ^k ln^p ρ), dressing, partial sums |
| `rays.jl`, `refs.jl` | field values on 8 rays; Hylleraas and close-coupling reference values |
| `origin.jl` → `out_origin.txt` | map A, plain and dressed: cancellation, sector floor, errors |
| `series.jl` → `out_series_matched.txt`, `out_series_fit.txt` | map B coefficients, scaling, partial sums against references |
| `selfcheck.jl` → `out_selfcheck.txt` | map B against itself (c, N) and g along the rays |
| `coeffs.jl` | coefficients of all chains at the nodes (cache `tempdir()/fock_matching/mapped_st*.jls`, 2.5 GB) |
| `decay.jl`, `fit.jl`, `best.jl` → `out_fit_*.txt`, `out_best.txt` | decay condition, tables over settings, window rule |
| `build_fit.jl` | chain at the fitted E and constants → `data/fit_*.jls`, `data/rays_fit_*.jls` |
| `tailfit.jl` → `out_tailfit_*.txt` | exponent of the oscillating tail per node |
| `figdata.jl`, `figure.jl` | `data/fig_*.csv`, `mapped.png` |

    julia -t 8 --project=../matching rays.jl;  julia --project=../matching refs.jl
    julia --project=../matching origin.jl > out_origin.txt
    julia -t 8 --project=../matching coeffs.jl st1 96 32 24 64 60,72 0.5,1.0,1.5,2.0 -2.9077,-2.9037,-2.8997
    julia -t 8 --project=../matching coeffs.jl st2 96 32 24 64 60,72 0.5,1.0,1.5,2.0 -2.9037264,-2.9037244,-2.9037224
    julia -t 8 --project=../matching coeffs.jl st3 96 32 24 64 60,72 0.5,1.0,1.5,2.0 -2.9037243791,-2.9037243771,-2.9037243751
    julia -t 8 --project=../matching coeffs.jl st4 112 40 24 80 70,80 0.5,1.0,1.5,2.0 -2.9037243791,-2.9037243751
    julia -t 8 --project=../matching fit.jl st4 robust;  julia -t 8 --project=../matching best.jl
    julia -t 8 --project=../matching build_fit.jl st4 2 -0.2561814 40 50 128 96
    julia --project=../matching series.jl st4_c1_40_50;  julia --project=../matching selfcheck.jl st4_c1_40_50
    julia -t 4 --project=../matching tailfit.jl st4 1 20 80 70 80
    julia --project=../matching figdata.jl st4_c1_40_50 st4_c1_40_50;  julia --project=../matching figure.jl
