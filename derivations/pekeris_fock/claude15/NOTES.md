# PHASE 14 (T3, core_pan): the panel core of psi40 as integrals of elementary functions

Run from the repo root, e.g. `julia -t 8 --project=. derivations/pekeris_fock/claude15/core_pan.jl 24`.
Status words: DERIVED = algebra/calculus done by hand here; VERIFIED = numerical check listed in the table.

## Setting and result in one paragraph

R = 1, x = (x1, x2) = (cos a, sin a cos th) in the unit disk ("Coulomb disk": the e1-e2 plane of S^3), l_q = 1 - q.x.
Panels p = ap, am (F_a, b = +-x1), r1, r2 (F_r, y = -r1, -r2); Coulomb centres c = e2 (1/xi), -e1 (1/r1), +e1 (1/r2).
panel core = Z P1 + Z^2 P2 + Z^3 P3, P1 = L4+[-2 V0 Fa1], P2 = L4+[2 V1 Fa1 - 2 V0 (Fa2 + Fr2)], P3 = L4+[2 V1 (Fa2 + Fr2)]
(Faj = Z^j part of both F_a panels, Fr2 = both F_r panels). It needs the 12 functions L4+[V_c F_p] (each with its Z^1, Z^2
polynomial weights). ALL 12 are now verified integrals of elementary functions:

| pair (centre, panel) | case | elementary integrand | after one closed-form integration |
|---|---|---|---|
| (e2, ap), (e2, am), (-e1, r1), (+e1, r2) | M matching | **2-D** | not found (see "What resists") |
| (-e1, ap), (+e1, am), (e2, r1), (e2, r2) | V centre = arc start | 3-D | **2-D, density = dilogarithms** (closed form) |
| (+e1, ap), (-e1, am) | O centre = minus arc start | 3-D | **2-D, density = dilogarithms; elementary on half of the domain** |
| (+e1, r1), (-e1, r2) | A centre antipodal to the smoothing centre | 3-D | 2-D only with a genus-one fibre integral as density |

By charge sector: V0 x F_a (Z^1, Z^2): 2-D elementary. V0 x F_r: 3-D elementary / 2-D with dilogarithmic density.
V1 x F_a (Z^1, Z^2): same. V1 x F_r: half 2-D elementary (matching centre), half 3-D elementary with a genus-one obstruction.
So a strictly elementary 2-D integrand exists for 2 of the 6 non-zero charge-level functions (and half of a third); for the
others the dimension is 3, or 2 with an explicit non-elementary but classical (Li2) density; one family (A) resists.

## Derivation

1. **Geometry of a panel** (paper eq. 5, re-checked: `checks.jl` (1), 1e-15). For each panel there are an orthonormal pair
   (nhat, a) of Coulomb-square points: ap: (-e1, e2), am: (+e1, e2), r1: (e2, -e1), r2: (e2, +e1), and
   lam^2 = 4y^2 t^2 = 2 t^2 l_a,   E^2 := P + lam^2 = (1+t^2)^2 l_m,  m = kappa(t) nhat, kappa = (1-t^2)/(1+t^2).
   a is the smoothing centre, nhat the start of the arc p(t), m the point where the chord p(t)-a meets the nhat axis.
2. **asin form** (DERIVED; new): atan(sqrt(P)/lam) = asin(sqrt(P)/E) and asin(z)/z = int_0^1 du (1 - z^2u^2)^(-1/2) give
       Ahat/sqrt(P) = (2/pi) int_0^1 du [ (1-u^2)(1+t^2)^2 l_m + 2 u^2 t^2 l_a ]^(-1/2).
   No Coulomb factor in the numerator (unlike the u-form of the README), so nothing has to cancel: every panel is an areal
   charge with kernel l_q^(-1/2) on the triangle (nhat, 0, a) of the disk, with elementary density ~ L(t(q)) x algebraic.
3. **Uniform 3-D form** (DERIVED; VERIFIED 1e-15 for all 12 pairs, `rep3d.jl`). With V_c = sqrt(cc) l_a'^(-1/2)
   (cc = 1 for e2, 2 for -+e1) and one Feynman parameter,
       L4+[V_c F_p^(j)](x) = (2 sqrt(cc)/pi^2) int_0^1 dt L(t) int_0^1 du N^(-1/2) int_0^1 dtau/sqrt(tau(1-tau)) Z[Q_t^(j); q'](x),
       q = (W2 m + W3 a)/N, W2 = (1-u^2)(1+t^2)^2, W3 = 2u^2t^2, N = W2 + W3, q' = tau a' + (1-tau) q,
       Q_t^(j) = c0^(j)(x) + c2^(j)(x) t^2 (quadratic in x),  Z[Q; q] = L4+[Q(x)/(1 - q.x)]  (elementary zonal solutions).
4. **Matching centre a' = a** (the README mechanism; DERIVED for all four pairs, VERIFIED 3e-15, `rep2d.jl`):
       L4+[V_a F_p^(j)] = (2 sqrt(2cc)/pi) int_0^1 dt t L(t) int_0^1 du Z[Q_t^(j); q]/D0,
       q = (2t^2(1-u^2) a + u^2(1-t^4) nhat)/D0, D0 = 2t^2(1-u^2) + u^2(1+t^2)^2, 1-|q|^2 = 4t^2u^2(1+t^2)^2/D0^2.
5. **Areal-density form** (DERIVED; VERIFIED 1e-16 for V, O, A, `density.jl`). At fixed t the map (u, sigma) -> q' (sigma the
   Schwinger form of tau) is rational. In barycentric coordinates (b1, b2, b3) of q' in the triangle (a', m(t), a), T = t^2:
       du dsigma sigma^(-1/2)/D0 = W d^2q',   W = t / [2 sqrt2 Area_t sqrt(b1 b3) ((1+T)^2 b3 + 2T b2)],
       L4+[V_c F_p^(j)](x) = (2 sqrt(cc)/pi^2) int d^2q' sum_{k=0,2} rho_k(q') Z[c_k^(j); q'](x),  rho_k(q') = int dt L(t) t^k W(t; q').
   rho_k does not depend on the target x (and is unique: its moments are the Taylor coefficients of V_c F_p at x = 0).
   The fibre (the t for which q' lies in the triangle) decides the class of rho; with q' = nu nhat + mu a:
   * V (a' = nhat), domain triangle (nhat, 0, a), fibre (t0, 1): b3 = mu is constant, one square root of a quadratic:
         rho_k = m^(3/2)/(2mu^2) J_k,  J_k = int_{t0}^1 L t^k dt/((1+m t^2) sqrt(g t^2-(1-m))),  m = mu/(1-nu), g = 2/(1-nu)-1-m.
   * O (a' = -nhat), domain triangle (-nhat, nhat, a), fibre (0, t1), t1 = min(1, sqrt(A/B)), A = 1-mu-nu, B = 1-mu+nu:
         rho_k = m^2(1+nu)/(2mu^(5/2)) I_k,  I_k = int_0^{t1} L t^(k+1) dt/((m+t^2) sqrt(A-B t^2)),  m = mu/(1+nu).
   * A (a' = -a), domain triangle (-a, a, nhat), fibre (0, t1) with t1 < 1, A-+ = 1 -+ mu - nu, B-+ = 1 -+ mu + nu:
         rho_k = sqrt2 int_0^{t1} L t^(k+1) dt/((A+ + B+ t^2) sqrt((A- - B- t^2)(A+ - B+ t^2))),  t1^2 = min(A-/B-, A+/B+)
     (`checks.jl` (2), 6e-16). Genus one in t (the log needs t, not t^2); modulus k^2 = (1-(mu+nu)^2)/(1-(mu-nu)^2).
6. **Closed densities** (DERIVED; VERIFIED 1e-15 against quadrature of the fibre, `closed_density.jl`). t = t0 cosh(phi),
   Y = e^phi (case O after t -> 1/t) rationalise everything; L becomes log|(Y+a1)(Y+a2)/((Y-a1)(Y-a2))|, a1,2 = e^(-+phi1),
   cosh(phi1) = 1/t0, and int log|Y-c| dY/(Y-z) = log|Y-c| log((Y-z)/(c-z)) + Li2((Y-c)/(z-c)) with z = i e1, i/e1,
   e1 = (1+sqrt(1+m t0^2))/(sqrt(m) t0):
   * V: J_inf := int L dt/sqrt(g t^2-(1-m)) = (pi^2/4 - 2 chi2(eps))/sqrt(g), eps = a1^2 (Legendre chi2);
     J_0 = 16 terms of Re[log log + Li2] (function `Jclosed`); J_2 = (J_inf - J_0)/m.
   * O, nu < 0: same primitives on (a2, inf) (`Iclosed`); I_2 = I_inf - m I_0, I_inf = [2 sqrt(B) asin(sqrt(B/A)) + sqrt(A-B) log((A-B)/A)]/B.
   * O, nu > 0 (fibre does not reach t = 1; a1,2 on the unit circle; the integral is complete and closes by residues):
         I_0 = pi [pi/2 - atan(sqrt((T0-1)/(1+m T0))) - atan(sqrt m)]/sqrt(A + m B), T0 = B/A;  I_inf = pi (1 - sqrt(1-A/B))/sqrt(B).
     ELEMENTARY: on the sub-triangle (0, nhat, a) the O pieces are 2-D integrals of elementary functions.
7. **Zonal solutions** (`zonal.jl`). Z[Q; q] for the six monomials of a quadratic Q from the README profiles u_inv, u_log, u_xlog.
   Two changes were needed (the q-derivative formulation of k4/core_a0.jl fails at both ends; negative result for that code):
   * |q|^2 < 0.2: series in (z = q.x, rho^2) with H_m = rho^m U_m(c) by recurrence, analytic at q = 0 (the (rho, c) series loses
     second derivatives like eps/rho^2);
   * otherwise only tangential derivatives (rotation of q), radial ones removed by c/l = (1/l - 1)/rho:
     L[x_perp/l] = -(x_perp/rho) u_log', L[c x_perp/l] = (x_perp/rho)(1/20 - u_log'/rho),
     L[x_perp^2/l] = (x_perp^2 u_xlog'' - c u_xlog' - u_log + u_xlog + rho c/20)/rho^2, L[c/l] = (u_inv + 1/32)/rho, ...
     so the purity constant M(rho) enters by value only (its om-derivatives cancel like eps om^(-3/2)); and
     (2/pi) M_inv = -(1+z^2)(A+B)/24, A = -1/2 - z - z^2 log(1-z), B = (-log(1-z) - z - z^2/2 - z^3/3)/z^4 - z^2/6,
     z = rho/(1+sqrt(om)) (DERIVED from the U_m expansion 1/(1-rho c) = (1+z^2) sum z^m U_m; = Mzonal to 1e-15, stable to om = 1e-38).
   Limitation: the profiles are differentiated in c = cos(gamma) through gamma, so accuracy degrades like eps/sin^2(gamma),
   sin(gamma) >= sin(a) sin(th): collinear targets (th -> 0, pi) are not covered (th = 0.066 still gives 2e-14).

## Structural by-products (DERIVED, VERIFIED where stated)

* **Poisson source of N0** (momentum space; VERIFIED 3e-14 on the whole grid, `source_identity.jl`). The 6-D Fourier transform
  of C(r_i + t^2 r_j, t r12) is 32 pi^2 t/(|k_i+k_j| (t^2 k_i^2 + k_j^2)^2) (the factorisation of P + lam^2 again), and
  int_0^1 t L(t) dt/(t^2 a + b)^2 = atan(sqrt(a/b))/((a+b) sqrt(ab)). Hence the F_a panel moment has the ELEMENTARY transform
  32 pi^2 atan(k_i/k_j)/(|k_i+k_j| k_i k_j (k_i^2+k_j^2)), and in position space
      Delta_6 int_0^1 dt L(t) C(r_i + t^2 r_j, t r12) = -(4/pi) atan(r_j/r_i)/(r_i r_j r12),
      (Lambda^2+3) N0(+-cos a, -xi/sqrt2) = (2 sqrt2/pi) {a, pi-a}/(xi sin a),   (Lambda^2+3) N0(-v, -r_j) = (2/pi)(pi-b)/(r_j sin b), b = acos v.
  (Lambda^2 + 3 is -4 x the conformal Laplacian of S^3.) L(t) = int_0^t 2 d eta/(1-eta^2) is the weight left when the isotropic
  propagator 1/(k_i^2+k_j^2) is combined with 1/(eta^2 k_i^2 + k_j^2). N2 has no such elementary source (its transform has a dilogarithm).
* **Fourth dimension.** With t = tan(phi/2): L(t) = atanh(sin phi) (inverse Gudermannian) and, by homogeneity of C,
  dt C(a_j, 2t r_j) = (dphi/2) C(r_i - cos(phi) r_j, sin(phi) r_j): electron j rotated by phi about the nucleus into a fourth
  dimension, seen from electron i. For F_a (t = tan(phi/2) again) the argument is the point of the Thales semicircle over the
  segment r_j r_i, (r_i+r_j)/2 + cos(phi)(r_i-r_j)/2 + sin(phi) r12 e4/2, seen from the nucleus.
* Individual panels are analytic on the (X, Y) rectangle: the spectral L4+ of each V_c F_p converges like the full chain
  (n = 24 vs 48: 1e-16), which gives a cheap reference for every piece (`ref_spectral.jl`).

## Verification (Float64)

| item | check | result |
|---|---|---|
| 12 functions L4+[V_c F_p^(j)], 2-D forms (M: elementary; V, O: closed density; A: fibre quadrature) | vs spectral L4+ (n = 40), 4 points, j = 1, 2 (`table.jl`) | <= 1.4e-14 (M 3e-15, V 2e-16, O 1.4e-14, A 2e-16) |
| same, uniform 3-D form, tanh-sinh h = 1/8 (51^3 nodes) | same | <= 2.3e-14 (h = 1/6: <= 1.6e-11) |
| complete panel core P1, P2, P3 from the 2-D forms | vs (C_j - X_j - classical core_j): C_j 60-digit charge sectors (claude9/spec40.txt), X1, X3 closed (claude13), classical core = spectral L4+ of V x `FockExpansion.classical` Z-coefficients and 12 psi41^(2)pure; 24 points (`core_pan.jl`) | <= 1.5e-15, 1.3e-14, 2.8e-14 |
| closed densities V, O | vs tanh-sinh of the fibre, 15 points | <= 5e-13 relative (typ. 1e-15) |
| asin form, linear forms; A weight; Li2 | `checks.jl` | 1e-15, 6e-16, 3e-16 |
| N0 source identity | spectral (Lambda^2+3)^(-1), n = 24, 32, 40, all four panels | <= 1.1e-13 on the grid |

Target was 1e-10; BigFloat was not attempted (the zonal code and the panel rule are Float64).

Timings (8 threads, Apple silicon): complete panel core 1.3 s per point from the 2-D forms (per pair: M 0.15 s single-threaded
part dominates, V 0.05 s, O 0.1 s, A 0.1 s; 121^2 outer nodes, h = 1/12); 3-D form 0.3 s per pair at h = 1/6 (39^3), 0.8 s at 1/8.

Integrands: all are analytic inside the parameter cubes with endpoint singularities only, so tanh-sinh converges
geometrically. M: log at t -> 1 (L), log at u -> 0, t -> 0. 3-D: in addition log(1-|q'|) at tau -> 1. Density form: rho has
inverse-square-root edges (b1 -> 0 or b3 -> 0) and log ridges where the fibre end reaches t = 1 (the line nu = 0 in O and A,
visible in `density_map.png`); the domains are split there. The tanh-sinh tails must reach 1e-37 (tmax = 4) for the
inverse square roots: with tmax = 3.2 the error plateaus at 1e-11.

## What resists / negative results

* **Case A** (V1 x F_r with the non-matching centre): the unique 1/l-density is a genus-one integral (item 5); no change of
  representation was found that makes the fibre rational. The fibre never reaches t = 1 (a "complete" integral), but unlike
  O, nu > 0 it does not close: integrating the log by parts leaves int atan(algebraic) dt/(1-t^2) on the elliptic curve.
* **Elementary 2-D integrand for V and O**: impossible by this mechanism, since the density is unique and is a genuine
  dilogarithm where the fibre reaches t = 1. Weight count: these pieces look like weight 5 (2-D x Li2 x zonal), the matching
  ones weight 4.
* **Goal (2), one more closed-form integration for the matching pieces: not achieved.** (i) The u-integral at fixed t is the
  two-centre function L4+[Q atan(sqrt(P)/lam)/(lam sqrt(P))] with centres a, p(t) at a t-dependent angle and a weight-1
  source; expected weight 3, no closed form derived. (ii) Integrating the density form along rays from the origin (where c is
  constant in Z) needs sqrt(1-|q|^2) and |q| along the ray: a square root of a quartic in t, genus one. Not pursued further.
* No analogue of the N0 source identity for N2; the per-t kernel obeys Delta_6 C(a, lam) = two-centre algebraic source
  (rational in r_i^2, r_j^2, r12 with denominator (r_i^2 + t^2 r_j^2)^2; derived, not separately verified, not used).
* k4/core_a0.jl-style q-Hessians of the pure zonal solutions are numerically unusable for |q| -> 1 and |q| -> 0 (see item 7).

## Files

* `core_pan.jl` — THE evaluator `core_pan(alpha, theta; method = :two | :three)` -> (P1, P2, P3) and the check against the charge sectors.
* `panels.jl` (panel data by charge), `zonal.jl` (stable zonal solutions, tanh-sinh), `rep3d.jl` (uniform 3-D form),
  `rep2d.jl` (matching 2-D form), `density.jl` (areal-density form, all cases), `closed_density.jl` (Li2 / elementary densities).
* `ref_spectral.jl` (spectral reference for every piece), `table.jl` (per-pair table), `checks.jl`, `source_identity.jl`.
* `density_map.jl`, `density_map.py`, `density_map.png` — the densities rho_0 on the Coulomb disk (V, O, A).
