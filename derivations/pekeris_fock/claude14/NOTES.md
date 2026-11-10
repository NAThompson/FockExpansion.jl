# PHASE 14 core_cl (claude14): the "classical" part of the psi40 core — class, obstruction, one-dimensional integral

Targets: A5 = L4+[psi41^(2)pure], A1..A4 = L4+[V0 D^(1)], L4+[V1 D^(1)], L4+[V0 D^(2)], L4+[V1 D^(2)] (D^(j) = Z^j coefficient of
`FockExpansion.classical`).

**Outcome in one paragraph.** No weight-3 polylogarithmic closed form was found, and none exists in the natural product class at
the sizes tested (precise statement in section 4, spans and residuals in section 7); the reason is identified (section 5): a resonance of the zonal problem at k = 4 puts Li2(kappa e^{i gamma}) into
the Feynman integrand, on a target-dependent genus-one curve (analogous to, but not the same curve as, the elliptic panels of psi30).
What IS obtained: (i) A5 as a ONE-dimensional integral with an explicit closed-form integrand (Li2, log, algebraic), checked against the
256-bit spectral data (section 6); the same formula with r = 1 is a pure (no fitted Y4 shift) one-dimensional integral for
psi41^(2); (ii) an exact word calculus in the separating coordinates that decides membership of L4+[source] in a polylogarithmic class
by sparse linear algebra, reproduces every closed sector of claude13 and explains exactly which two-centre sources are closed
(numerator degree <= 2) and which are not (degree 3, or a second L4+); (iii) the exact word form of W, U', L and of the whole classical
part D of psi30.  Status labels: PROVED = exact algebra / identity checked symbolically, VERIFIED = numerics, CONJ = evidence only.

## 1. Separating coordinates and the alphabet (PROVED, elementary)

    beta = acos(v),   phi = (alpha - beta)/4 + pi/8  in [0, pi/4],   eta = (alpha + beta)/4 - 3pi/8  in [-pi/4, 0]
    alpha = 2phi + 2eta + pi/2,  beta = 2eta - 2phi + pi,   exchange alpha -> pi - alpha  <=>  (phi, eta) -> (-eta, -phi)
    psi := phi + eta = alpha/2 - pi/4,   chi := phi - eta = (pi - beta)/2
    Lambda^2 = -[d_phi sin(4phi) d_phi - d_eta sin(4eta) d_eta]/(sin 4phi - sin 4eta)

    s = sin(alpha) = cos(2phi+2eta),  c = cos(alpha) = -sin(2phi+2eta),  v = -cos(2phi-2eta),  g = sin(beta) = xi sqrt(1+v) = sin(2phi-2eta)
    sigma = sqrt2 cos(psi),  d = r1-r2 = -sqrt2 sin(psi),  r1 = cos(psi+pi/4),  r2 = sin(psi+pi/4),  xi = sqrt2 cos(chi),  sqrt(1+v) = sqrt2 sin(chi)
    Q = xi sigma = cos 2phi + cos 2eta,   sigma + xi = 2 sqrt2 cos(phi) cos(eta),   d + xi = 2 sqrt2 cos(phi+pi/4) cos(eta+pi/4)
    s - v = 2 cos 2phi cos 2eta,   s + v = -2 sin 2phi sin 2eta,   s^2 - v^2 = (s sin theta)^2 = -sin 4phi sin 4eta
    edges of the rectangle = collinear configurations, corners = the points +-e1, +-e2 of S^3.

Every even function (polynomial in r1, r2, xi of even degree, 1/xi, V1 = 2 sigma/s, ...) is a Laurent polynomial in
zeta = e^{2i phi}, omega = e^{2i eta}, possibly over powers of s, g.  Letters (all of the form cot(x + m pi/4) dx):

    one-variable words I_w(x), I_{w a}(x) = int_0^x I_w(t) a(t) dt,  a in {'0': 1, 's': cot t, 'c': -tan t, 'p': cot(t+pi/4), 'm': cot(t+3pi/4)}
    I_s = log sin x (regularised), I_c = log cos x, I_p = log(sqrt2 sin(x+pi/4)), I_m = log(sqrt2 cos(x+pi/4)),
    I_0s(x) = int_0^x t cot t dt = L(x) of src (`FockExpansion.L`),   I_0c(x) = -T(x)
    four families: x = phi, eta, psi, chi.  Words not starting with 's' are analytic at x = 0.

Known atoms in this language (PROVED by differentiation; checked numerically through the PDE machine and, for D, against src):

    L = log(sigma + xi) = (3/2) log 2 + I_c(phi) + I_c(eta)
    U' = u(phi) + u(eta),    u = 4 (I_0s + I_0c - I_0p - I_0m) + pi (I_m - I_p)          (a SUM of one-variable functions)
    W  = c v [u(phi) + u(eta)] + 4 v g (phi - eta) - 4 s c (phi + eta)                      (valid on the whole domain, no folding)
    D (classical part of psi30) = polynomials x { I_0s, I_0c, I_0p, I_0m, I_c, I_p, I_m, x, x^2 at x = phi, eta;
                                                  I_0p, I_0m, I_p, I_m at psi;  I_0s at chi }      (`sourcesD.py`; vs src: <= 5e-30)

So orders 2-4 so far use only words of length <= 2 in a 5-letter alphabet (4th roots of unity in e^{2ix}), in four one-variable
families; psi30's D is the first place where the psi (alpha) and chi (beta) families occur.

## 2. The word-space form of the PDE (PROVED; `wordpde.py`, `wordpde2.py`, `wordpde4.py`, `wordsym.py`)

Write f = sum_u P_u F_u with F_u iterated integrals (independent over rational functions) and P_u Laurent polynomials over
s^J c^Jc g^K.  With E := d_phi s4phi d_phi - d_eta s4eta d_eta + 32 (s4phi - s4eta), (Lambda^2 - 32) f = h  <=>  E f = -(s4phi - s4eta) h, and

    E(P F) = E(P) F + sum_a [2 s4 (dP)(dlog a) + P d(s4 dlog a)] F^(a) + P sum_{a,b} s4 (dlog a)(dlog b) F^(ba)       (phi part minus eta part)

(F^(a): last letter a stripped).  Matching the coefficient of every F_u gives a sparse linear system with small rational entries;
its solvability decides membership exactly for the chosen class (word weight <= wmax, Laurent degree <= deg, denominator powers).
Facts found with it:

* E z^n = (i/2)[(n-4)(n+8) z^(n+4) - (n+4)(n-8) z^(n-4)], z = e^{i x}: the only polynomial solutions of E P = 0 are Y40, Y42, c v
  (top-weight coefficients are k = 4 harmonics); with 1/s, 1/g allowed the kernel gains the two singular zonal harmonics
  cos(3 alpha)/sin(alpha), cos(3 beta)/sin(beta) (kernel dimension 5, exact rational nullspace).
* Validation: T1..T6-type sources (sigma/xi, sigma s/xi, V1 xi^3, sigma xi, s v, 1) are solvable at weight 2 with polynomial
  coefficients (residual 1e-13..1e-15).  The homogeneous space inside the two-family class is 8-dimensional.
* s and 1/s need the denominator 1/s and are then solvable at weight 1.  Explicitly (ODE in alpha, `zonal_s.py`; new, claude13 only
  had the combination 2L4+[1/s] + 5L4+[s]):

      L4+[s]   = [ (alpha - pi/2) cos(3 alpha)/45 - 17 sin(3 alpha)/450 + pi cos(2 alpha)/40 - pi/72 ] / (pi sin alpha),   P4 s = -8/(15 pi) Y40
      L4+[1/s] = [ -2 (alpha - pi/2) cos(3 alpha) + sin(3 alpha) - pi ] / (36 pi sin alpha),                              P4 (1/s) = 4/(3 pi) Y40
* L4+[W_A] (W = W_A + pi W_B, W_A the part with rational coefficients, W_B = c v (u1(phi)+u1(eta)), u1 = I_m - I_p) IS solvable at
  weight 3 with polynomial coefficients (not extracted: useless without the other sector, see below).

## 3. Negative results of the machine (VERIFIED, exact linear algebra in floating point; tables in section 7)

psi41^(2)pure = k comb - (7k/(90 pi)) W_A + const + Y4,  k = 1 - 2/pi,
comb = -s v/18 + Q(10s + 15v - 6)/90 + (Y40 + 4Y42)(I_c(phi) + I_c(eta))/54 - (7/90) W_B  (rational data), so A5 is in the class iff
comb (plus a Y4 source, kept free) is solvable.  It is not, in any class tried, and neither are the simplest cubic two-centre sources
Q s = sigma xi s and Q v = sigma xi (1 - xi^2) (so L4+[sigma xi^3] is NOT of the F_k type although L4+[V1 xi^3] = F4 is):
see the table.  The residuals decrease slowly with the size of the class and never drop: the expansion does not terminate.
No combination of {Q s, Q v, Y40 L, Y42 L, W_B} is solvable either (residual-span singular values all nonzero).

## 4. What the class is

**Criterion (PROVED at the level of the zonal problem, section 5).**  For a two-centre source N(x)/(d xi), N a polynomial of degree n
in x in S^3, (L4+)^r of it is a one-dimensional Feynman integral whose integrand lies in
Q(z, zb, kappa^2)[Li_1(z), ..., Li_rho(z), c.c.], z = kappa e^{i gamma}, with rho = r for n <= 2 and rho = r + 1 for n = 3
(the generating function l^(n-1) log l has harmonic shifts k = n, n-2, ..., -n, and the factor 1/(m^2 - 9) of L4+ has a double pole
against 1/j exactly when |k| = 3; `chk_res.py`: the Li2 coefficient of L4+[l^2 log l] is -(z^3 + zb^3)/(24 (1+k2)^2), zero for
log l and l log l).  rho = 1 (the F_k and psi41^(2)): the t-integral is a weight-2 polylogarithm in the alphabet above —
this is the rank-5 module.  rho = 2 (A5; L4+ of sigma xi^3 = (1-u)(1-w)^2/(d xi) + ..., sigma xi s, sigma xi v, all of numerator degree 3, while T1..T6 have
degree <= 2 — this is exactly the line the machine draws between solvable and unsolvable sources): the integrand is Li2 on the curve

    C_x :  r^2 = 2t(1-t),  y^2 = rho^2 - (p.x)^2,    equivalently  Y^2 = (s^2/4) S^4 -+ c v S^2 + g^2,   S = sqrt(2t/(1-t)),

of genus one for generic x (invariant c^2 v^2/(s^2 g^2) = cot^2(alpha) cot^2(beta); psi30's panel quartic (1-b)q^4 - 2v q^2 + (1+b),
b = +-cos(alpha), has invariant v^2/s^2 = cos^2(theta): a different family).  d/dx of the integrand contains
log|1-z| d(gamma) ~ log(l) R dt/(r y): an elliptic differential times a logarithm.

**Statement.**  VERIFIED: A5, and the rational and 1/pi sectors of A1..A4, are not in the product class "Laurent polynomials/(s g)
x words of weight <= 3 in the one-variable families" at the sizes of section 7.  CONJ (from the mechanism above, not proved; a
weight-3 function with genuinely mixed two-variable symbols is not excluded, section 8): they are not polylogarithms at all but
"elliptic weight 3" — integrals over C_x of (weight-2 polylogarithm) x (algebraic differential), one weight above the psi30 panels
and on a different curve family.  For A1..A4 there is no Feynman representation, so the conjecture rests on the membership test
and on analogy only.  If true, the split of the core into "classical" and "panel" parts is not a split into polylogarithmic and
elliptic functions, and only the sum has a chance of being simpler.

## 5. Zonal calculus (PROVED; `feyn2.py`, series checked to 1e-26..1e-34)

For p in the unit ball: a = p.x, b = |p|^2, rho = sqrt(b), cos(gamma) = a/rho, kappa = (1 - sqrt(1-b))/rho, z = kappa e^{i gamma}
(a = (z+zb)/(1+z zb), b = 4 z zb/(1+z zb)^2; (1-z)(1-zb) = (1+kappa^2)(1 - p.x)).  kappa^(m-1) U_(m-1)(cos gamma) = Im(z^m)/Im(z) is a harmonic of
degree m-1 in x, on which Lambda^2 - 32 = 4(m^2 - 9).  Hence, for Phi(z; kappa^2) = sum_m phi_m z^m,

    f = [Phi(z) - Phi(zb)]/(z - zb)   =>   (L4+)^r f = [Phi_r(z) - Phi_r(zb)]/(z - zb),   Phi_r = sum_{m != 3} phi_m z^m/(4(m^2-9))^r      (pure, exactly)

    1/l :      Phi0 = (1+k2) z/(1-z)                       (l = 1 - p.x, k2 = kappa^2 = z zb)
    log l :    Phi1 = z log(1-z) - k2 log(1-z)/z - z log(1+k2)
    l log l :  Phi2 = Phi1 - (z Phi1 + k2 Phi1/z)/(1+k2)        (multiplication by z + zb:  Phi -> z Phi + k2 Phi/z;  z^-n == -k2^-n z^n, z^0 == 0)

Closed forms after one and two inversions (output of `show_phi.py`; Li2 = dilogarithm, lg = log(1-z)):

    Phi0, r=1:  -(1+k2)(z^6-1) lg/(24 z^3) + (1+k2)(z^5 - 6z^4 - 3z^3 + 2z^2 + 3z + 6)/(144 z^2)
    Phi0, r=2:  (1+k2)(z^6+1) Li2/(576 z^3) + (1+k2)(z^6-1) lg/(1728 z^3) - (1+k2)(3z^5 - 48z^4 - 15z^3 + 8z^2 + 15z + 48)/(20736 z^2)
    Phi1, r=1:  -(z^2-1)^2 (k2 z^2 + 2k2 - 2z^2 - 1) lg/(96 z^3) + z log(1+k2)/32
                + (5k2 z^5 - 12k2 z^4 - 6k2 z^3 + 28k2 z^2 - 12k2 z - 24k2 - 16z^5 + 24z^4 + 3z^3 + 4z^2 + 6z + 12)/(1152 z^2)
    Phi1, r=2:  (k2 z^6 - 2k2 - 2z^6 + 1) Li2/(2304 z^3) + (z^2-1)(7k2 z^4 + 7k2 z^2 - 20k2 - 20z^4 + 7z^2 + 7) lg/(27648 z^3) - z log(1+k2)/1024
                - (33k2 z^5 - 228k2 z^4 - 78k2 z^3 + 212k2 z^2 - 192k2 z - 528k2 - 144z^5 + 528z^4 + 30z^3 + 44z^2 + 78z + 228)/(331776 z^2)
    Phi2, r=1,2: in `show_phi.py` output (same shape; Li2 coefficient (k2^2 z^6 + 10k2^2 - 5k2 z^6 - 5k2 + 10z^6 + 1)/(11520 z^3 (1+k2))).

The Li2 terms are exactly the resonant ones (z^(+-3) Li2(z)).

## 6. A5 (and psi41^(2)) as a one-dimensional integral (VERIFIED)

Source of psi41^(2): B sum_+- Q_+-/(d_+- xi), Q_+- = -1/3 - (7/3)w + (5/3)w^2 +- u w, u = cos alpha, w = v, B = (pi-2)/(3pi);
1/(d xi) = (1/(sqrt2 pi)) int_0^1 dt/(sqrt(t(1-t)) l), p_+- = (+-t, 1-t, 0, 0).  With H_j^(r)(p) := (L4+)^r of 1/l, log l, l log l (section 5)
and d_i = d/dp_i (acting through z(p), zb(p)):

    (L4+)^r [B sum Q/(d xi)] = (B/(sqrt2 pi)) int_0^1 dt/sqrt(t(1-t)) sum_+- [ -H_0^(r)/3 + (7/3) d_2 H_1^(r) + (5/3) d_2^2 H_2^(r) +- d_1 d_2 H_2^(r) ]

r = 0 reproduces the source (1e-25), r = 1 is psi41^(2)pure, r = 2 is A5.  No harmonic shift constants are needed (the m = 3 term is
dropped for every t), unlike src/feynman_k4.jl.  The integrand is bounded at both ends (t = sin^2 x removes the square root).
Implementation: `feyn2.py` (sympy -> mpmath; needs 4x working precision near the ends because 1 - |p|^2 = 2t(1-t) is formed by
cancellation; a Julia version should pass omega = 2t(1-t) separately as src/feynman_k4.jl does).

## 7. Verification and negative-result tables

Positive checks

| item | check | result |
|---|---|---|
| zonal closed forms Phi_j, r = 0, 1, 2 (section 5) | closed form vs 70-term series at z = 0.3+0.4i, kappa^2 = 0.37 (`feyn2.py`) | 1e-21 (truncation) .. 3e-34 |
| Feynman formula, r = 0 | integral vs the source B[V1(5xi^3/6 - xi) + sigma(xi - 1/xi)], 25 digits | agree to all 25 digits |
| r = 1: psi41^(2)pure | integral (20 digits) vs closed form of claude13, 4 points; no Y4 component | <= 3e-23 |
| **r = 2: A5** | integral at 30 digits vs 256-bit spectral L4+[psi41^(2)] (claude13/e80.txt, n = 80), 271 random points (`a5chk/all30.txt`) | max 9.6e-29 (270 points <= 1e-30) |
| A5, high precision | 60 digits, 4 further points (`a5chk/hi.txt`) | <= 1.6e-64 |
| word form of D | vs `FockExpansion.classical`, Z = 1, 2, 3, 3 points, 30 digits (`sourcesD.py`) | <= 5e-30 |
| word forms of L, W (hence U') | vs `parts13` of claude13, 4 points incl. alpha > pi/2, 40 digits (`chk_W.py`); in the machine T1, T2, T4, sigma xi, s v, 1 are solvable | <= 1.4e-40; residual 1e-12..1e-15 |
| L4+[s], L4+[1/s] (section 2) | ODE symbolic (`zonal_s.py`): 2L4+[1/s] + 5L4+[s] + (s + 8Y40/(15pi))/4 = 0 exactly; vs 256-bit spectral, 3000 points (`chk_zonal.py`) | 7e-70 (working precision) |

The acceptance bar of 1000 points was not reached for A5 (271 + 4 points; 25 s per point in mpmath, stopped for the usage budget);
the formula has no fitted parameter.

Membership tests (relative least-squares residual of the word-space system; Y40, Y42 source coefficients free; controls in the same run)

| class (weight <= 3; Laurent degree; denominators) | unknowns | controls Q, s v, W_A | Q s | Q v | comb (A5) | F6 rational sector |
|---|---|---|---|---|---|---|
| phi, eta words; deg 3; none (`spqr_e.log`) | 4267 | 1e-15 | 2.8e-2 | 8.6e-2 | 2.1e-2 | 1.3e-2 |
| phi, eta words; deg 3; s g (`eigh_33101.log`) | 9667 | 4e-12 | 5.6e-3 | 2.0e-2 | 3.7e-3 | 7.8e-4 |
| phi, eta words; deg 4; s g (`eigh_34101.log`) | 12787 | 4e-12 | 3.6e-3 | 1.2e-2 | 2.2e-3 | 6.3e-4 |
| phi, eta, psi{0,p,m}, chi{0,s} words; deg 2; s g (`eigh4_32101.log`) | 13027 | 4e-12 | 5.9e-3 | 2.4e-2 | 4.5e-3 | - |
| weight <= 2 only: full two-variable integrable-symbol space, 16 letters (197 functions), deg 2, s g (`t8.py`) | 2364 | 1e-12 | 9.5e-3 | 3.6e-2 | (needs weight 3) | - |

("F6 rational sector" = s v/2 - Q(3s+3v-2)/3 - (Y40+4Y42)(I_c(phi)+I_c(eta))/6 + (2/3)W_B: L4+[F6] = (L4+)^2[sigma/(xi s)] is the simplest
second iterate and is not in the class either.  Earlier runs with other normalisations: `t5_*.log`.  A solvable source drops to 1e-12
as soon as the class is large enough (e.g. s: 2e-2 without, 3e-12 with the denominator 1/s); the sources above only improve slowly,
as any analytic function approximated by polynomials would.)

A1..A4 in the four-family class of the fourth row, by constant sector of the source V D^(j) (`eigh4_32101.log`)

| source | [1] | [1/pi] | [log 2], [G/pi], [pi] |
|---|---|---|---|
| V0 D^(1) | 8.2e-3 | 4.0e-3 | solvable (<= 5e-12) |
| V1 D^(1) | 4.8e-3 | 7.2e-2 | solvable (<= 1e-11) |
| V0 D^(2) | 1.3e-2 | 6.3e-2 | solvable (<= 2e-11) |
| V1 D^(2) | 1.3e-3 | 7.4e-2 | solvable (<= 9e-12) |

The log 2, G/pi and pi sectors are algebraic two-centre sources of low degree and are closed (F_k type); the rational and 1/pi sectors,
which carry the weight-2 words of D, are not in the class.

## 8. Not done / failed

* No closed form for A5, A1..A4 (see section 4).  The t-integral of section 6 was not reduced further (e.g. to named elliptic
  panel functions with polynomial coefficients); that would be the analogue of the psi30 panel formula and is the natural next step.
* A1..A4 have no one-dimensional representation here: D has no inverse-linear-form representation, and the machine only gives
  the negative membership result.
* The full two-variable symbol class (genuinely mixed dilogarithms across families) was tested at weight 2 only for the cubic
  sources (not solvable).  The weight-3 full-symbol system (22949 unknowns, `t11.py`) and the complete four-family system
  (18143 unknowns, `t10.py`/`t12.py`) were built but not solved: the sparse QR (`spqr_solve.jl`) did not finish in 2 CPU hours.
  So a weight-3 function with genuinely mixed symbols is not excluded by the linear algebra, only by the argument of section 4.
* L4+[W_A] and the log 2, G/pi, pi sectors of A1..A4 are solvable in the class but their explicit forms were not extracted (needs
  numerical evaluation of the words and a small fit of the homogeneous space; of little use without the other sectors).
* All PSLQ: none was needed in this phase (no constants were identified numerically).

## 9. Files

* `NOTES.md` — this file.
* `wordpde.py` (two families, polynomial coefficients), `wordpde2.py` (denominators s^J g^K), `wordpde4.py` (four families),
  `wordsym.py` (full integrable-symbol class), `sources.py` (L, U', W in words), `sourcesD.py` (D in words + check vs src),
  `export.py` + `spqr_solve.jl` (rank-revealing sparse QR), drivers `t1.py` .. `t14.py`, logs `t5_*.log`, `spqr_e.log`, `eigh_*.log`, `eigh4_32101.log`.
* `feyn2.py` (zonal calculus, the integral), `show_phi.py`, `chk_a5.py` -> `a5chk/`, `ref41.jl` -> `ref41.txt`, `ref_classical.jl`,
  `zonal_s.py`, `chk_zonal.py`, `chk_W.jl` + `chk_W.py`, `chk_res.py`.  Run python scripts with `uv run --with numpy --with scipy --with sympy --with mpmath python <script>`.
