# PHASE 14 (T2): psi40, every sector with a two-centre algebraic source — closed forms

All formulas are implemented in `psi40_sectors.jl` (generic number type) and checked there; run
`julia --project=../../.. psi40_sectors.jl`.

## Notation (R = 1, alpha folded to [0, pi/2]; everything is exchange symmetric)

    r1 = cos(a/2), r2 = sin(a/2), s = sin a, c = cos a, sigma = r1 + r2, d = r1 - r2, xi = r12, v = s cos(theta) = 1 - xi^2
    Q = xi sigma,  V0 = 1/xi,  V1 = 1/r1 + 1/r2 = 2 sigma/s,  beta = asin v,  g = cos(beta) = xi sqrt(1+v),  mu = cos(theta)
    Y40 = 4c^2 - 1,  Y42 = (3v^2 - s^2)/2,  Y40 + 4Y42 = 3(1 - 2 s^2 sin^2(theta)),  G = Catalan
    L  = log(sigma + xi)
    V' = sqrt(1+v) (beta + pi/2)
    U' = beta log(s^2/(g+c)^2) + (beta+a) log(1+mu) + (beta-a) log(1-mu)
         - Cl2(a-beta) - Cl2(pi+beta-a) + Cl2(pi-a-beta) + Cl2(a+beta) + pi log((d+xi)^2/(g+c))     (atom of psi41_z2)
    W  = c v U' + 2 xi v V' + s c (pi - 2a)

L4+ = inverse of Lambda^2 - 32 on the complement of Y40, Y42 (source projected, result with no Y4 component).
Only ONE weight-2 combination, W, ever occurs (the module atoms alpha, U', V' appear only through W), plus L and polynomials in
(s, v, Q). chi (order-2 function, `FockExpansion.chi`) is kept as an atom.

## Elementary inverses F_k = L4+[T_k]

    F_k = A_k + B_k L + w_k W/pi + a_k Y40 + b_k Y42

| k | T_k | A_k (algebraic) | B_k | w_k | P4 T_k = p0 Y40 + p2 Y42 |
|---|---|---|---|---|---|
| 1 | sigma/xi | -(pi+1)/(48pi) + s v/8 - Q(s+3v)/12 | -Y42/6 | 1/12 | -2/(3pi), 2 - 8/(3pi) |
| 2 | sigma s/xi | -(7pi+10)/(240pi) + 7 s v/40 - Q(13s+21v-6)/60 | -7Y42/30 | 1/6 | -4/(3pi), 14/5 - 16/(3pi) |
| 3 | V1 xi | -(pi+1)/(24pi) + s v/12 - Q(3s+v-2)/6 | -(Y40+Y42)/9 | 1/6 | 4/3 - 4/(3pi), 4/3 - 16/(3pi) |
| 4 | V1 xi^3 | -1/40 + s v/20 - Q(3s-v-2)/10 | -(Y40+Y42)/15 | 0 | 4/5, 4/5 |
| 5 | sigma xi | -1/(240pi) - Q/30 | 0 | 1/60 | -2/(15pi), -8/(15pi) |
| 6 | sigma/(xi s) = V0 V1/2 | -(3pi+4)/(24pi) + s v/2 - Q(3s+3v-2)/3 | -(Y40+4Y42)/6 | 2/3 | 2 - 16/(3pi), 8 - 64/(3pi) |

Y4 constants (exact; PSLQ in <1, 1/pi, G/pi> on 100-digit quadrature values, then matching to 1e-128):

| k | a_k (Y40) | b_k (Y42) |
|---|---|---|
| 1 | -(3pi+10)/(864pi) | (-92 - 27pi + 144G)/(432pi) |
| 2 | -(15pi+44)/(864pi) | (-3280 - 1053pi + 5040G)/(10800pi) |
| 3 | (-58 - 17pi + 96G)/(432pi) | (-44 - 13pi + 48G)/(216pi) |
| 4 | (-360 - 91pi + 480G)/(3600pi) | (120 + 67pi + 240G)/(1800pi) |
| 5 | -(15pi+37)/(10800pi) | -(15pi+37)/(2700pi) |
| 6 | (-22 - 9pi + 36G)/(108pi) | (-22 - 9pi + 36G)/(27pi) |

Single-centre inverses that occur:

    L4+[1] = -1/32,   L4+[v] = -v/20,   L4+[s v] = -v (2s + c (pi - 2a))/48,
    2 L4+[1/s] + 5 L4+[s] = -(s + 8 Y40/(15 pi))/4          (only this combination is needed; it is psi40^(4) up to a constant)

chi:  with (Lambda^2 - 12) chi = h_chi = (2/3) T6 - 8(pi-2) v/(3pi) and P4 chi = (3pi-8)/(45pi) (Y40 + 4Y42) (exact, PSLQ 60 digits),

    L4+ chi = (2 F6/3 + 2(pi-2) v/(15 pi) - chi + P4 chi)/20
            = -chi/20 - 1/240 - 1/(180pi) + (pi-2) v/(150pi) + s v/60 - Q(3s+3v-2)/90
              + (Y40+4Y42) [ -L/180 + (9pi - 254 + 180G)/(16200pi) ] + W/(45pi)

## psi40: E-dependent terms (general Z, a21) — complete

    psi40(E) - psi40(E=0) = E^2/96 + E [ -11/1152 - (1/720 + a21/10) v + Z M1 - Z^2 ( s/18 + 4 Y40/(135pi) + 11/288 ) ]

    M1 = 1/240 + 1/(180pi) + (pi+13) v/(225pi) - s v/60 + Q(7s + 7v + 2)/180
         + (Y40+4Y42) [ L/180 + (26pi - 11 - 30G)/(2700pi) ] - W/(45pi) - chi/10

(derivation: Z^1 source at E = 0 is 2chi - (4T1+T2)/18 - (6T3-T4)/36 - 2T5/3 + (8pi-76) v/(45pi), so
M1 = -(2pi-19)v/(225pi) - (4F1+F2)/18 - (6F3-F4)/36 - 2F5/3 + 2 L4+chi; Z^2 source 4/(9s) + 11/9 + 10s/9; Z^0 source
11/36 + (1/36 + 2a21) v - 2E/3.) psi40 is exactly quadratic in E; there is no E Z^3 or E Z^4 term.

## psi40: a21 dependence — complete

    d psi40/d a21 = -(psi41^(1) + Z psi41^(2)pure + Z^2 psi41^(3))/B,   B = (pi-2)/(3pi),  k = (pi-2)/pi
    psi41^(1) = k [3(32E-15) - 8(12E-5) xi^2]/2880,     psi41^(3) = -k (4+5s) v/120
    psi41^(2)pure = B (5F4/6 - F3 + F5 - F1)
       = 1/72 - 1/(120pi) - 7/(180pi^2) - k s v/18 + k Q(10s+15v-6)/90 + k (Y40+4Y42) L/54 - 7k W/(90pi) + a_h Y40 + b_h Y42
    a_h = (-638 + 99pi + 110pi^2 + 1200G - 600 pi G)/(16200 pi^2),   b_h = (-1238 + 219pi + 200pi^2 + 1200G - 600 pi G)/(4050 pi^2)

(same function as `psi41_z2` in src; a_h, b_h found here independently from the F_k constants and by direct quadrature +
PSLQ; they coincide with Codex's x32 candidates. The stored PSI41_Z2_PURE in src is off by -6.8e-19, +3.6e-18, confirmed.)

## psi40 at E = a21 = 0 by charge: psi40 = sum_j Z^j C_j (pure)

With psi30 = sum Z^j psi30^(j) at E = a21 = 0, psi30^(0) = xi(1+2v)/72, psi30^(3) = -sigma(2+5s)/36:

    C0 = 1/1152 + v/360                                                        (complete; README psi40^(0) at E = a21 = 0)
    C4 = s/36 + 7/288 + 2 Y40/(135pi)                                          (complete)
    C1 = X1 + L4+[-2 V0 psi30^(1)],     X1 = k (1/1536 + v/120) + (3F3 - 2F4)/36          [12 psi41^(1), 2 V1 psi30^(0)]
    C3 = X3 + L4+[ 2 V1 psi30^(2)],     X3 = k (v/50 + v(2s + c(pi-2a))/96) + (2F1 + 5F2)/18   [12 psi41^(3), -2 V0 psi30^(3)]
    C2 = L4+[12 psi41^(2) + 2 V1 psi30^(1) - 2 V0 psi30^(2)]

    (3F3-2F4)/36 = -1/480 - 1/(288pi) + s v/240 - Q(9s+7v-6)/360 - (Y40+Y42) L/180 + W/(72pi)
                   + (-730 - 243pi + 1440G)/(129600pi) Y40 + (-1340 - 459pi + 720G)/(64800pi) Y42
    (2F1+5F2)/18 = -1/96 - 1/(72pi) + s v/16 - Q(5s+9v-2)/72 - Y42 L/12 + W/(18pi)
                   - (80 + 27pi)/(5184pi) Y40 + (-1400 - 441pi + 2160G)/(12960pi) Y42

**Remainder (the pure-Z core), precisely:**

    core = Z L4+[-2 V0 psi30^(1)] + Z^2 L4+[12 psi41^(2) + 2 V1 psi30^(1) - 2 V0 psi30^(2)] + Z^3 L4+[2 V1 psi30^(2)]

psi30^(1), psi30^(2) are the Z, Z^2 coefficients of `psi30` (Clausen "classical" part + elliptic panels). Everything else in psi40
(E, E^2, a21, E a21, Z^0, Z^4, and the X1, X3 parts) is now closed. `chk_core.jl` confirms this split against the 60-digit
charge sectors of claude9/spec40.txt with the repo Green's function: |C1 - X1 - core1|, |C2 - core2|, |C3 - X3 - core3| <= 1.1e-15
at three points.

## Verification

| item | check | result |
|---|---|---|
| F1..F6 | PDE Delta_6(R^4 F) + R^2 (T - P4 T) = 0, symbolic derivatives, 100 digits, 4 random points, arbitrary a, b (`pde13.py`) | <= 8.4e-100 relative |
| F1..F6 incl. exact a_k, b_k | vs 256-bit spectral L4+ (n = 80; n = 64 vs 80 agree to 1e-50), 3000 random points, no fitted parameter | 1.2e-64 .. 8.4e-63 |
| a_k, b_k, a_h, b_h | spectral-rule quadrature of the closed forms n = 128 vs 160: 1e-104; exact forms vs n = 160 values | <= 6e-128 |
| P4 T_k, P4 chi | PSLQ at 60 digits in Q(pi) (table above), used in the PDE check | exact |
| L4+ chi | vs spectral L4+[chi] (3000 points); PDE follows from the resolvent identity (P4 h_chi = 20 P4 chi holds for the table values) | 9.8e-65 |
| L4+[s v] | symbolic PDE (`pde_sv.py`) = 0 identically; vs spectral | 1.5e-76 |
| 2L4+[1/s] + 5L4+[s] | vs spectral | 1.3e-75 |
| d psi40/dE (Z = 1, 2, 3), E^2 coefficient, d psi40/d a21 | vs 256-bit spectral Fock chain, n = 64 (n = 48: 2e-39), 5 points (`chk_chain.jl`) | 3.6e-52, 3e-75, 2.3e-51 |
| E-odd, E^2, full E-part at E = -2.9037, d/da21 | vs repo Float64 `psi40` (finite differences; Z = 1, 2; 4 points) | <= 1.7e-14 (quadrature noise) |
| C0, C4 | vs claude9/spec40.txt | 1e-76, 1e-74 |
| core split C1, C2, C3 | `chk_core.jl` (repo Green's function) | <= 1.1e-15 |

All PSLQ went through `identify()` of pslq_grid.py (chance cap, positive control): module coefficients at 40 digits in
<1, pi, pi^2, 1/pi, 1/pi^2> (`ident13.py`, log `ident13.txt`), projections at 60 digits, Y4 constants at 98 digits in
<1, 1/pi, G/pi> (psi41: <1, 1/pi, 1/pi^2, G/pi, G/pi^2>) (`ident_const2.py` -> `y4exact.txt`). The Y4 constants are CONJ-exact
(PSLQ + 128-digit agreement), the rest is proved by the symbolic PDE up to those two constants per function.

## Failed / not done

* L4+[psi41^(2)] (part of the Z^2 core) is NOT in the rank-5 module with polynomial coefficients of degree <= 6, also not after
  multiplying by s, s^2, s^3: best held-out relative residual 1.4e-18 (245 unknowns) against 1e-74 for a genuine member
  (`fit13b.jl`, `fit13b_deg6.log`). Expected: weight-2 source, weight-3 answer.
* L4+[1/s] and L4+[s] separately were not put in closed form (only the combination above occurs).
* chi was fitted directly as a control (`ident13.txt`, "chi" rows): in the module but with two unidentified constants in that
  normalisation; not needed since chi is known.
* Trap for later scripts: Julia parses `2f1`, `8f3` as Float32 literals (20, 8000); write `2 * f1`.

## Files

* `psi40_sectors.jl` — THE deliverable script: all closed forms + checks (1) vs 256-bit data, (2) vs repo `psi40`.
* `NOTES.md` — this file. `simp13.py` — sympy collection of the assembled formulas.
* data: `gen13.jl` -> `d64.txt`, `d80.txt` (spectral L4+ of T1..T6, 1/s, s, chi); `gen13b.jl` -> `e64.txt`, `e80.txt` (s v, psi41^(2)).
* fit/identify: `fit13.jl` (`coef_*`), `ident13.py` (`ident13.txt`, `closed13.pkl`), `fit13b.jl` (`coefb_*`, `fit13b_deg6.log`).
* constants: `closed13.jl` + `const13.jl` -> `y4_96/128/160.txt`, `y4const.txt`; `ident_const.py`, `ident_const2.py` -> `y4exact.txt`;
  `chk_gl.jl` (independent Gauss-Legendre purity check), `chk3.jl`.
* checks: `pde13.py` (`proj13.pkl`), `pde_sv.py`, `chk_closed.jl`, `chk_combo.jl`, `chk_chain.jl`, `chk_core.jl`.
