# Independent results frozen before reading claude14

Recorded 2026-11-10 UTC (2026-11-09 Pacific). This file was written before any
claude14 file was opened. Numerical verification is continuing in x33_check.py.

1. **PROVED representation.** Put u=cos(alpha), v=sin(alpha)cos(theta),
   B=(pi-2)/(3pi), p_sigma(t)=(sigma*t,1-t), ell=1-p.x. If Z_f^(j)
   is the zonal pure j-fold inverse of f(ell), then

   A5 = B/(sqrt(2)*pi) sum_sigma integral_0^1 dt/sqrt(t(1-t))
        [-Z_inv^(2)/3 + (7/3)partial_p2 Z_log^(2)
         + (5/3)partial_p2^2 Z_xlog^(2)
         + sigma partial_p1 partial_p2 Z_xlog^(2)].

   Here f_inv=1/ell, f_log=log(ell), f_xlog=ell log(ell). Each Z^(2)
   is an explicitly summed, finite Li1/Li2 expression: x33_zonal.py and
   x33_zonal_tables.json. The m=2 harmonic is omitted exactly. The
   identity is not an ansatz or an interpolated fit.

2. **PROVED sufficient class.** After summing the zonal series, no sqrt(b)
   extension is needed. All coefficients and dilogarithm arguments lie in

       C_sigma: h^2=2t(1-t), d^2=b-a^2,
       b=t^2+(1-t)^2, a=sigma*t*u+(1-t)*v,
       r_+/-=(a +/- i d)/(1+h).

   This smooth biquadratic curve has genus one for u^2+v^2<1. A5 is a finite
   combination of meromorphic iterated integrals of length at most three
   on C_+ and C_-, with weight-two endpoint constants. Sufficient marked
   t-values: 0,1,infinity, zeros of b, zeros of b-a^2, and zero of 1-a.
   The highest-length word template is
   [omega, dlog(r_+/-), dlog(1-r_+/-)], with omega the rational-on-C
   coefficient differential from the displayed source operator. Lower
   words use dlog(1+h) and dlog(1-r_+/-).

3. **PROVED obstruction to algebraic integration by parts in this route.**
   The maximal Li2 coefficient has an even-in-h component i J/sqrt(b-a^2).
   x33_maxweight.py obtains its exact coefficient after the complete
   psi41 polynomial source operator. The outer measure therefore gives
   J(t)dt/sqrt(t(1-t)(b-a^2)). At u=1/3,v=1/4 this is non-exact in the
   elliptic curve function field for both signs; the pole-complete rational
   primitive ansatz is inconsistent. x33_curve.py gives exact Hermite
   reductions and nonzero real periods. Removing the resonant mode changes
   only the lower-weight/algebraic terms, so it cannot remove this Li2
   coefficient.

4. **CONJ, not proved.** A5 does not reduce to weight-three ordinary MPLs
   with algebraic coefficients. The non-exact elliptic differential is
   sharp evidence and an obstruction to one reduction route, not a proof
   against every possible transformation or cancellation of the completed
   integral. In particular, no asserted discontinuity isolates this
   coefficient from all lower-weight terms.

5. **PROVED source information, OPEN inverse class for A1--A4.** Exact
   18-atom rational output rows and a sufficient 16-letter source alphabet
   in t=exp(i(alpha-pi/2)/2), q=exp(i(beta-pi)/2) are exported. Multiplication
   by V0 adds q=+/-i coefficient poles. Explicit rational wedge equations
   characterize integrable weight-three symbols over that source alphabet;
   they are not asserted to be the inverse alphabet. A finite Fourier
   reduction in the separated X,Y chart is being tested separately.

6. **VERIFIED before freezing.** Six zonal series/PDE checks at 90 digits;
   three complete second-jet checks at 70 digits; all 16 exact symbolic
   checks pass; A5 integral at 65 digits agrees with the 256-bit n=96
   spectral inverse at the first two points to 69--70 absolute digits.
   Source rows agree with direct Julia classical() at four points within
   8.1e-91. n=80/96 reference differences for all five inverses are below
   2.3e-64. Peak n=96 Julia RSS is 982,777,856 bytes.

No closed ordinary-MPL expression for any Ai has been obtained. No
minimality theorem or non-MPL theorem is claimed.
