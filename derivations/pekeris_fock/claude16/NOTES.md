# PHASE 14, A1..A4 (claude16): closed algebraic sector, references, and the obstruction to a low-dimensional form

Targets: A1 = L4+[V0 D^(1)], A2 = L4+[V1 D^(1)], A3 = L4+[V0 D^(2)], A4 = L4+[V1 D^(2)], D^(j) = Z^j coefficient of
`FockExpansion.classical`. Status words: PROVED = exact algebra, VERIFIED = numerics listed in section 5, CONJ = evidence only.

**Outcome in one paragraph.** The goal (a one- or two-dimensional explicit integral for all of A1..A4) was NOT reached.
What is new and verified: (i) the complete word-weight-0 sector of A1..A4 (every term of V_c D^(j) whose coefficient function is
algebraic: all of the [log 2], [G/pi], [pi] constant sectors and the algebraic parts of the [1], [1/pi] sectors) in closed form
with no fitted constant, 7e-76 against the 256-bit spectral L4+ (section 2); (ii) the new single-centre inverse
L4+[v/s] = -s v/16; (iii) 256-bit references for A1..A4 at 70 points, n = 64/80/96 (section 5); (iv) a sharp statement of why
every route tried gives dimension >= 2 with a weight-2 integrand (equivalently 3 with an elementary one) for the remaining
"word" sector, i.e. nothing better than the Green's-function baseline (section 4). The remainder A_i^w = L4+[V_c (D^(j) - D_alg^(j))]
is of the same size as A_i itself (section 5), so the closed sector is a bookkeeping reduction, not the bulk.
No evaluator of the complete psi40 "from explicit pieces only" exists yet: A_i^w is still only available numerically.

## 1. Split of D by word weight (PROVED, elementary)

In claude14's word basis (iterated integrals with base point 0 in phi, eta, psi = phi + eta, chi = phi - eta) write

    D^(j) = D_alg^(j) + D_w^(j),

D_alg = the coefficient of the empty word (an odd polynomial in sigma = r1 + r2 and xi with constants in {1, 1/pi, pi, log 2, G/pi};
the d h0 terms cancel between the two families), D_w = all words of weight 1 and 2. D_alg collects: the remainder R of the paper,
the values L(pi/4) = (pi/8) log 2 + G/2 produced by shifting L(w +- pi/4), L(alpha/2), L((pi-alpha)/2) to base point 0, and
log 2 from log|2 cos w|. Explicitly (`alg.py`, `dalg.jl`; l2 = log 2):

    D_alg^(1) = sigma^3 (l2/8 - G/(2pi) + 1/72) + sigma^2 xi/72 + sigma [xi^2 (l2/9 - 4G/(9pi) - 1/9) - 13 l2/36 + 13G/(9pi) + 1/72]
                + xi^3 (5 l2/24 - 5G/(18pi) + pi/36 - 3/32 + 91/(144pi)) + xi (-l2/4 + G/(3pi) - pi/36 + 13/144 - 53/(72pi))
    D_alg^(2) = sigma^3 (l2/3 - 4G/(9pi) + pi/36 - 503/864) + 125 sigma^2 xi/288
                + sigma [xi^2 (-31 l2/48 + 61G/(36pi) - pi/144 - 4/9 - 53/(72pi)) - l2/48 - 29G/(36pi) - 7pi/144 + 101/72 + 53/(72pi)]
                + xi^3 (41/54 - 5pi/64) + xi (5pi/64 - 10/9)

(D_alg^(0) = xi/24 - xi^3/36 = psi30^(0), D_alg^(3) = sigma/12 - 5 sigma^3/36 = psi30^(3): the closed charges of claude13.)

## 2. Closed form of the weight-0 sector A_i^alg = L4+[V_c D_alg^(j)] (PROVED given the F_k; VERIFIED 7e-76)

V_c sigma^a xi^b reduces to the closed sources of claude13/claude14 (T1 = sigma/xi, T2 = sigma s/xi, T3 = V1 xi, T4 = V1 xi^3,
T5 = sigma xi; sigma^2 = 1 + s, xi^2 = 1 - v):

    V0 x {sigma, sigma^3, sigma xi^2, xi, xi^3, sigma^2 xi} = {T1, T1 + T2, T5, 1, 1 - v, 1 + s}
    V1 x {sigma, sigma^3, sigma xi^2, xi, xi^3, sigma^2 xi} = {2/s + 2, 2/s + 4 + 2s, 2/s + 2 - 2v/s - 2v, T3, T4, T3 + 2 T5}

With F_k = L4+[T_k] (claude13/NOTES.md, exact Y4 constants), L4+[1] = -1/32, L4+[v] = -v/20, L4+[s], L4+[1/s] (claude14, section 2) and

    L4+[v/s] = L4+[cos theta] = -s v/16        (NEW; l = 1 ODE F'' + 2 cot F' - 2F/sin^2 + 8F = -1/4, F = -sin^2(alpha)/16; `vs.py`;
                                                 a polynomial, no Y4 component)

the four functions are (I = L4+[1/s], S = L4+[s]):

    A1alg = -(1/32)(G/(18pi) - l2/24 + 1/96 - 5/(48pi)) + S/72 + F1 (17G/(18pi) - 17 l2/72 + 1/36) + F2 (-G/(2pi) + l2/8 + 1/72)
            + F5 (-4G/(9pi) + l2/9 - 1/9) - (v/20)(5G/(18pi) - 5 l2/24 - pi/36 + 3/32 - 91/(144pi))
    A2alg = I (G/pi - l2/4 - 1/6) + 5/1152 + S (-G/pi + l2/4 + 1/36) + F3 (G/(3pi) - l2/4 - pi/36 + 5/48 - 53/(72pi))
            + F4 (-5G/(18pi) + 5 l2/24 + pi/36 - 3/32 + 91/(144pi)) + F5/36 - (v/20 + s v/16)(8G/(9pi) - 2 l2/9 + 2/9)
    A3alg = -71/27648 + 125 S/288 + F1 (-5G/(4pi) + 5 l2/16 - pi/48 + 709/864 + 53/(72pi)) + F2 (-4G/(9pi) + l2/3 + pi/36 - 503/864)
            + F5 (61G/(36pi) - 31 l2/48 - pi/144 - 4/9 - 53/(72pi)) - (v/20)(5pi/64 - 41/54)
    A4alg = I (8G/(9pi) - 2 l2/3 - pi/18 + 325/432) + 89/6912 + S (-8G/(9pi) + 2 l2/3 + pi/18 - 503/432) + F3 (5pi/64 - 65/96)
            + F4 (41/54 - 5pi/64) + 125 F5/144 - (v/20 + s v/16)(-61G/(18pi) + 31 l2/24 + pi/72 + 8/9 + 53/(36pi))

(`closed_alg.jl`, function `A_alg`). All Y4 parts are those of the F_k, S, I; nothing is fitted. This is idea (d) of the task,
extended: the [log 2], [G/pi], [pi] sectors that claude14 found "solvable but not extracted" are entirely inside D_alg, and
no word-space linear algebra is needed for them.

## 3. What remains: the word sector A_i^w = L4+[V_c D_w^(j)]

D_w^(j) (from `claude14/sourcesD.py`): coefficients are odd cubic polynomials in (sigma, d, xi, h0), h0 = sqrt(1+v);
* [1/pi]: weight-2 words I_0s, I_0c, I_0p, I_0m of phi and eta (coefficients 4 K_m + ...), I_0p, I_0m of psi (zonal about e1,
  Z^2 only), I_0s of chi (zonal about e2), phi^2, eta^2, phi eta; plus weight 1 (the q_p p term);
* [1]: weight-1 words: log cos, log sin(. + pi/4), log cos(. + pi/4) of phi and eta, log r1, log r2 (Z^2), and alpha, beta
  linearly. In terms of distances these logs are logs of the perimeter sigma + xi, of the perimetric coordinates xi +- d,
  and of (2 + sigma xi +- d h0) (the antisymmetric combinations; d h0 = cos 2phi - cos 2eta involves the fourth corner -e2).

Sub-pieces that are single-centre and reduce to ODEs (not carried out; they do not remove the obstruction): V0 x (chi-family
terms and the q_p-term with coefficient h0 (5 xi^2 - 4): functions of beta only); V1 x (psi-family terms: l = 0, 1 in cos theta).
Everything else is "cross": a word in one family times an algebraic function singular at a centre of another family.

## 4. Why no low-dimensional form was obtained (statements DERIVED by hand; none of this section was machine-checked)

Caveats: the identities in (c) are short product-rule computations and were not verified numerically; the elementary/elliptic
dichotomy in (a) is read off the form of the variation-of-parameters integrals; the analytic continuation in (d) assumes that
D stays regular across the edges of the (alpha, beta) diamond, where individual words (letters s at 0, m at pi/4) are singular.

(a) **Nested zonal route (idea a).** The zonal calculus exists for L3: with W = U sin(gamma), W'' + (25/4) W = -(1/4) sin(gamma) f,
    and for f = l_q^(-3/2) both variation-of-parameter integrals are of the form int Poly(w) (a + b w^2)^(-3/2) dw
    (w = sin(gamma/2) resp. cos(gamma/2)), hence elementary (algebraic, asinh/asin of sqrt forms: the "smoothed Coulomb" atoms
    of the psi30 panels). Dually, for L4 the same integral with l_q^(-3/2) is int Poly(sin^2 u)(a + b sin^2 u)^(-3/2) du: elliptic.
    So: odd k <-> half-integer powers of l_q, even k <-> integer powers. Each multiplication by V_c = l_c^(-1/2) flips the parity
    and, to restore it, costs a re-expansion of l^(-n-1/2) at an interior point into 1/l's (two parameters, or one when the
    centre lies on the line carrying the charges: on that line tau c + (1 - tau) q stays on the line). The harmonic
    coefficients of l_q^(-n-1/2), |q| < 1, in Im z^m/Im z are complete-elliptic in kappa, so the generating-function trick of
    claude14 has no analogue with a closed Phi(z). Honest count for L4+[V_c L3^-1[V_c' chi]]: edge parameter (1) + V_c' x zonal
    (2) + V_c x zonal (2) = 5 before any closed-form integration; psi30 itself shows that 2 of these integrate out at k = 3
    (D + one-dimensional panels), and claude15 gets the panel part of the core to 2 (matching) or 3. No mechanism found that
    brings the D part below 2.
(b) **Separation of variables (idea b).** -(s4phi - s4eta) V_c = trigonometric polynomial (2 s g = s4phi - s4eta is the product
    of the four corner distances up to a constant), so for the phi and eta families the Sylvester right-hand side is a FINITE
    sum of products a_i(phi) b_i(eta) with a_i, b_i = trig polynomials x one-variable words. The rank-one Sylvester solution
    f = (1/2 pi i) oint dmu (A_phi - mu)^-1 a (x) (A_eta - mu)^-1 b is a one-dimensional integral, but over solutions of
    [d w d + 32 w - mu] u = a (w = sin 4x): a Heun equation (singular points e^{4ix} = 0, inf, +-i... four regular
    singularities), explicit only at the mu of the three k = 4 harmonics. An ODE reduction needs b to be an eigenfunction of
    A_eta; A_eta raises the trigonometric degree by 4, so only the eta-factors of Y40, Y42, c v qualify (and those are resonant).
    Not explicit; this is the same obstruction that makes claude14's word system non-terminating.
(c) **Resolvent / dressing identities (idea c).** Exact identities found (all PROVED by the product rule
    Lambda^2(ab) = a Lambda^2 b + b Lambda^2 a - 8 grad a . grad b, Lambda^2 xi^n = n(n+4) xi^n - 2n(n+1) xi^(n-2), |grad xi|^2 = (2 - xi^2)/4):
      * conformal: Lambda^2 V0 = -3 V0 (and each 1/r_i), so (Lambda^2 - 32)(V0 F) = V0 Lambda^2 F - 8 grad V0 . grad F - 35 V0 F for any F;
      * for (Lambda^2 - 21) f = h:  (Lambda^2 - 32)(xi^n f) = xi^n h + (n^2 + 4n - 11) xi^n f - 2n(n+1) xi^(n-2) f - 8n xi^(n-1) grad xi . grad f,
        e.g. n = 1:  L4+[V0 f] = -xi f/4 + (1/4) L4+[xi h - 6 xi f - 8 grad xi . grad f] (mod Y4);
      * X = grad(x2) . grad = -2 xi grad xi . grad (conformal Killing field of e2): [Lambda^2, X] = -4X - 2 x2 Lambda^2, hence
        (Lambda^2 - 17)(X f) = X h - 2 x2 h - 42 x2 f.
    Every identity trades L4+[V0 f] for L4+ of xi^m f AND of xi^m X f; X f obeys its own equation whose dressing brings in X^2 f;
    the tower f, Xf, X^2 f, ... does not close (f is not finite under the conformal group). The top-weight coefficients of D are
    in ker L3 (as two-valued functions), but V_c times them is in no kernel Lambda^2 - c, and a particular solution of
    L4 a = V_c P is already weight 2 (W-type), so "a F - L4+[lower weight]" ends at L4+[W x algebraic], which is of A5 type.
    No atom of V_c D was found to satisfy (Lambda^2 - c) f = elementary.
(d) **Density / plane-wave reformulation.** S = V_c D^(j) continues analytically from the disk x1^2 + x2^2 < 1 to the square
    |x1|, |x2| < 1 (alpha = acos x1, beta = acos x2 real). Its unique 1/l-density on the Coulomb square has Radon transform
    R(u, p) = Im S(u/(p - i0))/(pi p); in the window min(u1,u2) < p < max(u1,u2) this is the alpha-odd (or beta-odd) part of
    V_c D at imaginary alpha: the monodromy alpha -> -alpha acts as (phi, eta) -> (-eta - pi/4, -phi - pi/4), sigma <-> d,
    inside the same alphabet. So the density is explicit in principle, but (CONJ, not computed) it is two-dimensional with
    weight-2 values; "2-D integral of elementary zonal solutions x weight-2 density" is no better than the Green's-function
    baseline (2-D with the elliptic azimuthal kernel x Cl2, or 3-D elementary). A one-dimensional form needs the generalized
    edge class int_edge dt sum_k w_k(t) N_k(x) G_k(l_p(t)); membership cannot be decided from the support of the density
    (log l_p already has a 2-D fan as 1/l-density), and no representation of a D atom in that class was found. Note that the
    naive edge logarithm is int dt/sqrt(t(1-t)) log l_p = 2 pi log((xi + sqrt2 r_i)/2), with letters shifted by pi/8 from the
    alphabet of D; the logs of D are perimetric (three-distance) logs.
(e) Partial waves about the matching centre (V0: SO(3) fixing e2; V1-only chains: independent electrons) reduce every
    V-chain to ODEs with elementary Green's functions ~ tan^(l+1/2)(beta/2) x polynomials rational in l, but the sum over l
    reproduces the azimuth-averaged kernel (elliptic): again the baseline.

Conclusion (CONJ, in line with claude14): A_i^w has no representation of dimension 1 with a Li2-type integrand by any of the
mechanisms that work for A5 or for the panels; the natural level of the complete pure-Z core is the one reached by claude15
for the panels (2-D elementary for matching pieces, 2-D with Li2 density or 3-D elementary otherwise), and for the D part
even that level has not been derived. The cleanest next step is (d): compute the alpha-odd / beta-odd monodromy of V_c D^(j)
in words (exact), which gives the Radon data of the areal density and decides whether the D density is of the same
(t, u)-family type as the panels (then V0 psi30^(1) as a whole would be one 2-D elementary superposition).

## 5. Verification

| item | check | result |
|---|---|---|
| D_alg bookkeeping | `gen16.jl` evaluates V_c D_alg^(j) directly from the K_m, N_m, e, R formulas (`dalg.jl`), independent of the T_k reduction of `alg.py` | (enters next row) |
| A1alg..A4alg closed forms (section 2), no fitted parameter | vs 256-bit spectral L4+, 70 points (40 random + first 30 of claude9/spec40.txt): n = 64 / 80 / 96 | 1.1e-51 / 3.8e-64 / 7.4e-76 (max over the four) |
| L4+[v/s] = -s v/16 | ODE residual exact (hand check: (6 cos^2 + 6 sin^2 - 2)/16 = 1/4); enters A2alg, A4alg above | exact |
| spectral references A1..A4 (full V_c D^(j)), `g80.txt`, `g96.txt` columns 3-6 | n = 64 vs 80, 80 vs 96, max over 70 points | 2.7e-51, 1.1e-63 |
| sizes over the 70 points | max abs(A_i) = 4.8e-3, 6.1e-3, 6.1e-3, 2.7e-2; max abs(A_i^w) = 3.0e-3, 5.2e-3, 3.4e-2, 5.4e-2 (`sizes.jl`) | closed and word sectors are of the same size and partly cancel |

Not done: no PDE check was needed beyond the above (A_alg is a linear combination of functions already PDE-verified by
claude13/14 plus one polynomial); no assembly of psi40 at E = a21 = 0 (it would still need the spectral A_i^w, i.e. it would
repeat claude15's check C_j = X_j + P_j + classical core); no PSLQ was used.

## 6. Files

* `alg.py` (sympy: D_alg and the reduction of V_c D_alg^(j) to closed sources), `vs.py` (L4+[v/s]; note the printed F has the
  wrong sign of the variation-of-parameters formula, the residual line shows it: the solution is F = -sin^2/16).
* `dalg.jl` (D_alg, generic number type; `zcoef`), `closed_alg.jl` (`A_alg(alpha, theta)` and the check), `sizes.jl`.
* `gen16.jl` -> `g64.txt`, `g80.txt`, `g96.txt`: alpha, theta, A1..A4, A1alg..A4alg (256-bit spectral), 70 points; header = Y4
  projections of the eight sources. Run: `julia --project=../../.. gen16.jl 96 40 16 30 g96.txt` (about a minute),
  `julia --project=../../.. closed_alg.jl g96.txt g80.txt`.
