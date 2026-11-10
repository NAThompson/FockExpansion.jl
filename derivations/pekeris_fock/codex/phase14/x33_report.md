# TASK_codex_33 — A5: a verified elliptic iterated-integral representation

2026-11-09 Pacific. Independent work was frozen in `x33_independent.md` before
reading `claude14/`. No package files or previous reports were edited; no commits.

**Result:** A5 has an exact one-dimensional dilogarithmic representation and a
finite representation by meromorphic iterated integrals of length at most three
on explicit genus-one curves. Its PDE and pure normalization agree with the
independent spectral inverse well beyond 50 digits. An exact non-exactness
certificate for its highest-dilog coefficient obstructs a direct algebraic
integration-by-parts reduction. **It does not prove that A5 is non-MPL.** The
ordinary-MPL reduction/minimal class of A5, and the inverse classes/closed forms
of A1–A4, remain OPEN. In particular, this is not a completed solution of all
five requested function-class questions.

## 1. Status ledger

| Item | Status | Result / limitation |
|---|---|---|
| Pure twice-inverted zonal masters | **PROVED** | Explicit finite Li1/Li2 sums, resonance omitted termwise; exact symbolic derivative PDE certificates |
| A5 one-dimensional representation | **PROVED** | Formula (1) below, with no fitted coefficients or unknown harmonic constants |
| A5 genus-one length-at-most-three sufficient class | **PROVED** | Explicit curve, marked divisor, and word templates below; an upper class, not a minimality theorem |
| A5 PDE, purity and spectral agreement | **VERIFIED** | Four points; PDE residual <=1.37e-68; spectral error <=1.11e-69; working-precision holdout included |
| Highest-dilog curve differential | **PROVED** | Non-exact in the elliptic function field at u=1/3,v=1/4, separately for both source centres |
| A5 is not an ordinary weight-three MPL | **CONJ** | Elliptic-kernel evidence only. A valid isolating discontinuity/non-MPL proof is OPEN |
| Classical source alphabet and output rows | **PROVED / VERIFIED** | Exact rational 18-atom rows for D1,D2,V0D1,V1D1,V0D2,V1D2; 24 numerical comparisons below 8.1e-91 |
| A1–A4 inverse alphabet, occurring words, closed forms | **OPEN** | Source alphabet is not promoted to the answer alphabet |
| Simple finite separated Fourier reduction of A1–A4 | **PROVED limited negative result** | Fails for all 32 tested formal weight-two atom rows; not an actual-function or non-MPL obstruction |
| Comparison with Claude | **VERIFIED source identities only** | Co-sign the L and U decompositions in sources.py; no closed-form result artifact was available to co-sign |

## 2. Exact reduction of A5 to three zonal masters

Use global S3 disk coordinates

    u = cos(alpha), v = sin(alpha) cos(theta), u^2+v^2 < 1,
    B = (pi-2)/(3pi), L = (Lambda^2-32)^+.

The algebraic source h of the pure psi41^(2) is

    h/B = sum_{sigma=+1,-1} Q_sigma(u,v)/(d_sigma xi),
    Q_sigma = -1/3 - 7v/3 + 5v^2/3 + sigma u v,
    d_sigma = sqrt(2(1-sigma u)), xi = sqrt(1-v).

Thus psi41^(2)pure = L h and **A5 = L^2 h**. The harmonic shifts of the
stored closed form are not needed to derive this identity.

Feynman parameterization gives

    1/(d_sigma xi) = 1/(sqrt(2) pi) integral_0^1
                    dt/[sqrt(t(1-t)) (1-p_sigma(t).x)],
    p_sigma(t) = (sigma t,1-t), x=(u,v,...).

For f_inv(ell)=1/ell, f_log(ell)=log ell, f_xlog(ell)=ell log ell, define

    Z_f^[j](p,x) = L^j[f(1-p.x)].

The exact answer furnished here is

    A5 = B/(sqrt(2) pi) sum_sigma integral_0^1 dt/sqrt(t(1-t))
         { -Z_inv^[2]/3 + (7/3) partial_p2 Z_log^[2]
           + (5/3) partial_p2^2 Z_xlog^[2]
           + sigma partial_p1 partial_p2 Z_xlog^[2] } at p=p_sigma(t).       (1)

Only the parameter derivatives displayed in (1) are used. They differentiate
finite Li1/Li2 expressions; the implementation uses exact second-order jets,
not finite differences. Replacing `[2]` by `[1]` gives psi41^(2)pure.

**Why interchange is legitimate.** For p approaching either endpoint of this
line, the L2(S3) norm of 1/(1-p.x) is O((1-|p|)^(-1/4)). The Feynman measure
then gives an integrable O(t^(-3/4)) bound. Q_sigma is bounded. The pure
operator L is bounded on L2 (norm 1/20), so the original Q/ell integral
commutes with L and L^2. Parameter derivatives reproduce Q/ell before
inversion. Each zonal master is pure, hence so is (1). No numerical purity
constant is being inferred.

## 3. Finite Li1/Li2 formula for every master

Put rho=|p|<1, c=p.x/rho, s=sqrt(1-c^2),

    h=sqrt(1-rho^2), z=rho/(1+h), r=z(c+i s),
    ell=1-rho c.

Chebyshev U_m(c)=sin((m+1)gamma)/sin gamma satisfies
Lambda^2 U_m=4m(m+2)U_m. Write f(ell)=sum f_m U_m(c).
For n=m+1>=4,

    f_m = z^(n-1) A_f(n,z),
    A_inv = 1+z^2,
    A_log = -1/(n-1)+z^2/(n+1),
    A_xlog = A_log(n)-rho/2 [A_log(n-1)/z+z A_log(n+1)].

Let c^[j]_{f,a,k}(z) be the exact partial-fraction coefficients

    A_f(n,z)/(n^2-9)^j = sum_{a=-3}^3 sum_{k=1}^j c^[j]_{f,a,k}(z)/(n-a)^k.

They are exported in `x33_zonal_tables.json`; the export also checks these
rational identities exactly. Define

    H_f^[j](r,z) = sum_{a,k} c^[j]_{f,a,k}(z) r^a
                  [Li_k(r)-sum_{l=1}^{3-a} r^l/l^k].

Then, for j=1,2,

    Z_f^[j] = f_0/(-32)^j + 2c f_1/(-20)^j
              + Im H_f^[j](r,z)/(4^j z s).                              (2)

There is **no n=3 term**. For the low modes, set C=log((1+h)/2) and

    g0=C+z^2/2, g1=-z+z^3/3, g2=-z^2/2+z^4/4.

The pairs (f0,f1) are

    inv:   (1+z^2, (1+z^2)z),
    log:   (g0,g1),
    xlog:  (g0-rho g1/2, g1-rho(g0+g2)/2).

Formula (2), together with its small coefficient table, is a finite closed
form for each zonal master. It is not a finite ordinary-MPL expression for A5.

**Symbolic derivative PDE check.** With D_r=r partial_r, exact differentiation
of the finite dilogarithmic expressions gives

    (D_r^2-9) H_f^[2] = H_f^[1].

The low modes give the same identity. Using W=sin(gamma) Z and
(Lambda^2-32)Z=-4(W''+9W)/sin(gamma), this proves
(Lambda^2-32)Z_f^[2]=Z_f^[1]. `x33_symbolic.py` verifies the identity as a
rational identity with Li2 and log retained as independent formal atoms;
it is not a sampled PDE fit.

## 4. The sufficient A5 alphabet is elliptic

Use tau for the Feynman parameter here, to distinguish it from the source
chart t of section 6. Set

    a = sigma tau u+(1-tau)v, b=tau^2+(1-tau)^2, D=b-a^2,
    C_sigma: h^2=2tau(1-tau), d^2=D,
    r_+/-=(a +/- i d)/(1+h).

Every coefficient c in (2) is even in z. Since z^2=(1-h)/(1+h) and
rho/z=1+h, **no sqrt(b) extension is required**. All coefficients, parameter
derivatives, and dilogarithm arguments in (1) lie on C_sigma.

The h and d double covers have four distinct branch values in the strict
physical disk. Riemann–Hurwitz gives genus one. The quotient

    E_sigma: Y^2=tau(1-tau)D,  Y=h d/sqrt(2)

has discriminant

    -4(1-u^2)^2(1-v^2)^2(1-u^2-v^2),

which is nonzero throughout that disk. This identity is checked exactly.
Both curves degenerate on the collinear boundary u^2+v^2=1.

A sufficient finite marked divisor consists of all preimages of

    tau=0,1,infinity;
    b=0: tau=(1+i)/2,(1-i)/2;
    D=0: tau=[1+v Delta +/- i sqrt(1-u^2-v^2)]/[2-Delta^2], Delta=sigma u-v;
    1-a=0: tau=(1-v)/Delta, or infinity if Delta=0.

The last set contains the zeros of 1-r_+/-; zeros/poles of r_+/- and
1+h lie above b=0 or infinity. Parameter differentiation adds only poles
already in this divisor.

For an entirely finite iterated-integral interpretation, expand (1),(2)
into coefficient differentials omega multiplying Li2(r), Li1(r), C and 1.
The coefficients are specified by the partial-fraction table and the
four-term parameter operator in (1), so this is a constructive finite list.
With the convention that the first letter is the outermost integration,

    integral omega Li2(r(tau))
      = Li2(r(0)) I(omega)
        - log(1-r(0)) I(omega,dlog r)
        - I(omega,dlog r,dlog(1-r)).

Similarly Li1 contributes words of length <=2 and C contributes
I(omega,dlog(1+h)) and constants. Therefore the only length-three templates
needed by this representation are

    [omega, dlog r_+, dlog(1-r_+)],
    [omega, dlog r_-, dlog(1-r_-)]

on each C_sigma. All these words are integrable on the one-dimensional
curve. Endpoint values r_+/-(0)=v +/- i sqrt(1-v^2) contribute ordinary
weight-two constants/functions of the external parameters. This is a
proved elliptic iterated-integral upper class, not a claim of minimal
elliptic weight or a normalized E4 table.

## 5. Exact surviving differential and limits of the obstruction

For a master, the coefficient of Li2(r_+) has the form

    sqrt(1-b) R_f(a,b) + i J_f(a,b)/sqrt(b-a^2),

where the three J's are

    J_inv  = a(4a^2-3b)(3b-4)/(288b^3),
    J_log  = -a(4a^2-3b)(3b^2-12b+8)/(2304b^3),
    J_xlog = -a(4a^2-3b)(15b^2-20b+8)/(11520b^3).

For coefficients of 1/sqrt(D), parameter differentiation is represented by

    T_j F = x_j partial_a F + 2p_j partial_b F
            + partial_pj F - (p_j-a x_j) F/D.

Consequently the full highest-dilog coefficient in (1) contains

    J_sigma = -J_inv/3+(7/3)T_2 J_log
              +(5/3)T_2^2 J_xlog+sigma T_1 T_2 J_xlog.

The outer measure leaves the elliptic differential

    J_sigma(tau) dtau/sqrt(tau(1-tau)D).

At u=1/3,v=1/4, its curves are

    E_+: Y^2=tau(1-tau)(287tau^2-294tau+135)/144,
    E_-: Y^2=tau(1-tau)(239tau^2-246tau+135)/144.

`x33_maxweight.json` contains J exactly. `x33_curve.json` contains exact
Hermite reductions J=P A'+P' A/2+R and their certificates. The remainders
are nonzero. More strongly, a rational odd primitive must have the form
A(tau)Y with

    A=N/[(2tau^2-2tau+1)^4 D^2], degree N<=10.

The pole orders force this complete ansatz: poles of J have orders 5 at b=0
and 2 at D=0; the differential is regular at 0,1 and both points at infinity.
The exact rational systems for N are inconsistent for both signs. Thus the
differentials are not algebraic exact differentials on E_sigma.

Their half real-oval integrals are, respectively,

    -0.01529382879931484140600061870153402585554535703205240126013796446224773143289842813,
     0.001024942440804431261822442106958743039792228727225093226622486822553450480317422062.

Resonance subtraction cannot change this Li2 coefficient: it only removes
a finite algebraic zonal harmonic term.

**What is not proved:** non-exactness excludes eliminating this differential
by an algebraic primitive in this representation. It does not exclude dlog
reductions, dilogarithm functional identities, new algebraic arguments,
cancellation with lower-length terms, or cancellation between the two
centres. Indeed the two quotient curves have the same j-invariant
45118016/26775 at this test point, so they must not be treated as independent
elliptic families. No isolated discontinuity of the complete A5 has been
shown to equal either period. These gaps are why “A5 is non-MPL” remains
CONJ rather than PROVED.

## 6. A1–A4: exact source data and a limited separation test

Let beta=acos(v), a0=alpha-pi/2, p0=beta-pi, and use the phase-seven chart

    t=exp(i a0/2), q=exp(i p0/2).

All algebraic coefficients are rational over Q(i,sqrt(2),pi,G,log(2))(t,q),
since

    sigma=(t+t^-1)/sqrt(2), delta=i(t-t^-1)/sqrt(2),
    xi=(q+q^-1)/sqrt(2), eta=i(q-q^-1)/sqrt(2),
    sin(alpha)=(t^2+t^-2)/2, v=-(q^2+q^-2)/2.

`x33_sources.json` exports all six output rows in the 18 actual atoms
used by `classical()`. A sufficient **source transcendental** alphabet is

    t, q;
    1-epsilon t q, t-epsilon q   (epsilon=1,-1,i,-i);
    1-q, 1+q;
    t-zeta  (zeta^4=-1).

There are 16 letters. V0 adds coefficient poles q=+/-i; V1's poles t^4+1=0
are already displayed. A coefficient pole need not be a transcendental letter.

The export includes all 101 nonzero wedges Omega_ij=dlog(li) wedge dlog(lj)
as exact rational multiples of dt wedge dq. For a constant-coefficient
length-three symbol sum c_ijk li tensor lj tensor lk, the exact integrability
conditions on this alphabet are

    for every k: sum_ij c_ijk Omega_ij=0,
    for every i: sum_jk c_ijk Omega_jk=0.

This specifies the integrable word space **conditional on that alphabet**;
it is not the occurring word space of any Ai, and algebraic output
coefficients are not silently included in a pure constant-coefficient symbol.

A further independent probe used X=alpha-beta,Y=alpha+beta and the separated
operator A_X-A_Y with A_z=partial_z cos(z) partial_z+2cos(z). The weighted
source coefficients are finite Fourier sums with frequencies up to 3/2.
The simplest finite half-integer solution ansatz, using only +/-1/2 in the
other coordinate, fails all eight formal weight-two atom rows for each Ai
(`x33_separation.json`, `x33_halfsector.json`). This is a sharply delimited
failed reduction, not a lower bound on actual-function rank or MPL class.
No closed Ai was obtained from it. Further work must actually invert these
sources, rather than infer an answer alphabet from their 18-state connection.

## 7. Numerical verification

The spectral references use the precision-generic Sylvester solver at
n=80 and n=96, 256 bits. Sources are projected before inversion and all
three S-state Y4 components are removed from the result. Maximum final
purity inner product is 8.74e-78.

| Check | Result |
|---|---:|
| Exact symbolic certificates | 19/19 PASS |
| Six master series comparisons, 90 digits | <=1.13e-92 |
| Six direct master PDE evaluations, 90 digits | <=2.92e-91 |
| Three full second-jet checks, 70 digits | <=4.15e-72 |
| 24 source-row comparisons with Julia classical(), 90 digits | <=8.05e-91 |
| n=80 versus n=96, all five inverses at four points | <=2.27e-64 |
| Same refinement for A5 alone | <=8.53e-67 |
| A5 PDE after exact symbolic master reduction, four points | <=1.37e-68 |
| A5 one-dimensional integral versus n=96, four points | <=1.11e-69 |
| A5 65-digit versus 80-digit evaluation, held-out precision | 8.66e-70 |
| Measured peak RSS, n=96 Julia / Python full check | 982,777,856 / 94,896,128 bytes |

The four angle pairs are (acos(1/3),acos(3/(8sqrt(2)))), (0.7,1.1),
(1.2,2.1), (2.3,2.0). At the first point,

    A5 = -0.00034303017387354719193507966192719616109041177105442381816480166344913437890815968

(the last digits here exceed the independently supported spectral precision).
All five inverse reference values and source projections are retained in
`x33_spectral80.txt` and `x33_spectral96.txt`; errors are in `x33_checks.json`.
The PDE check differentiates the finite master expression symbolically first;
it does not substitute the spectral inverse into its own defining equation.

## 8. Post-freeze Claude comparison

After recording `x33_independent.md`, I read the available `claude14/*.py`.
They contained finite word/PDE ansatz builders and trial drivers, but no
saved closed-form report, numerical residual artifact or finished evaluation.
No Claude module was imported or run.

**CO-SIGN** the source identities in `claude14/sources.py`, checked by an
independent transcription at four points to 80 digits:

    phi=(alpha-beta)/4+pi/8, eta=(alpha+beta)/4-3pi/8,
    log(sigma+xi)=log(2sqrt(2))+log cos(phi)+log cos(eta),
    U'=u(phi)+u(eta),
    u'(x)=16x/sin(4x)-2pi/cos(2x), u(0)=0.

Maximum discrepancies are 2.90e-81 and 8.44e-81. This checks the normalization
as well as the arguments. The ansatz's restriction to chosen separated
letters and bounded Laurent/rational coefficients is not an exhaustive
function-class theorem. There is no completed Claude closed form here to
co-sign or dissent from. A later result needs a new comparison.

## 9. Reproduction and remaining work

From the task directory, with Python having SymPy 1.14 and mpmath 1.3, run
these commands serially:

```sh
python3 -B codex/phase14/x33_zonal.py
python3 -B codex/phase14/x33_maxweight.py
python3 -B codex/phase14/x33_curve.py
python3 -B codex/phase14/x33_symbolic.py
python3 -B codex/phase14/x33_a5.py
python3 -B codex/phase14/x33_sources.py
python3 -B codex/phase14/x33_separation.py
python3 -B codex/phase14/x33_halfsector.py
julia --project=../.. codex/phase14/x33_source_ref.jl > codex/phase14/x33_source_ref.txt
julia --project=../.. codex/phase14/x33_spectral.jl 80 codex/phase14/x33_spectral80.txt
julia --project=../.. codex/phase14/x33_spectral.jl 96 codex/phase14/x33_spectral96.txt
python3 -B codex/phase14/x33_check.py --full
python3 -B codex/phase14/x33_compare.py
```

The current machine's Python dependencies were read from an existing local
uv cache via PYTHONPATH, without installing into or editing the project.
Scripts never read claude14 except the explicitly documented manual comparison;
the numerical comparison script contains an independent transcription.

**OPEN:** a genuine obstruction to all ordinary-MPL representations of A5,
or an explicit MPL reduction; a finite normalized elliptic-polylog table if
that is the preferred representation; and an actual inverse-class derivation
and closed forms for A1–A4. The source alphabet, a non-exact intermediate
elliptic differential, and a failed finite ansatz must not be promoted to
solutions of those remaining questions.
