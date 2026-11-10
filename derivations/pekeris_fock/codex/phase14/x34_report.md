# TASK_codex_34 — exact constant sectors; complete A1–A4 integrals OPEN

2026-11-09 Pacific. Writes are confined to `codex/phase14/x34_*` and one
append-only PHASE 14 entry in COLLAB.md. No commits or package changes.

**Main requirement not achieved:** I did not derive the requested
one-dimensional rational/log/Li2 integral, or a two-dimensional elementary
integral, for any of the complete A1–A4 functions. Nor did I obtain such a
representation for the suggested complete-classical-plus-panel recombinations.
This report does not call TASK 34 complete.

**New proved result:** all twelve requested solvable constant sectors have
explicit pure closed forms below. In deriving their normalization, I also
proved analytically all twelve Y4 constants of the six two-centre inverse
functions F1–F6. Those constants were previously CONJ-exact in
`claude13/NOTES.md`. The proof uses finite Fourier algebra and the ordinary
Catalan integral; it uses no PSLQ, spectral fitting, or guessed constants.

## 1. Status and scope

| Requirement / result | Status | Evidence or limitation |
|---|---|---|
| Complete A1–A4 low-dimensional integrals | **OPEN** | No qualifying integral derived; the standard S3 Green convolution is not counted as a solution |
| Better recombination with the panels / h30 | **OPEN** | The N0 identity does not by itself evaluate the composed inverse with multiplication by Vc |
| All twelve [log 2], [G/pi], [pi] source sectors | **PROVED** | Exact rational extraction and source-basis reduction, followed by explicit pure inverses |
| Y4 constants of F1–F6 | **PROVED** | Five common exact L/W moments and elementary algebraic moments; all twelve earlier constants reproduced |
| F1–F6 PDE identities | **PROVED** | Six independent rational identities in the separating chart |
| One-centre identities and normalization used below | **PROVED** | Exact PDE and purity certificates; parity for the odd-in-v functions |
| Numerical constant-sector formulas | **VERIFIED** | 48 comparisons, 12 sectors at four generic points; maximum error 3.756883e-64 |
| Purity in the numerical reference | **VERIFIED** | All three S-state Y4 components, maximum absolute moment 1.367649e-76 |
| Comparison with Claude16 | **CO-SIGN limited result** | All twelve constant-source rows agree exactly; no completed integral artifact existed at comparison |
| Minimal dimension / non-MPL claim for the full Ai | **OPEN** | Neither a failed bounded ansatz nor an intermediate elliptic curve proves an obstruction |

The independent result was frozen in `x34_independent.md` before listing or
reading `claude16/`. The main result was already marked OPEN in that freeze.

## 2. Definitions and the constant-sector convention

Let

    u = cos(alpha), v = sin(alpha) cos(theta), s = sin(alpha),
    sigma = cos(alpha/2) + sin(alpha/2), xi = sqrt(1-v), Q = sigma xi,
    Y0 = 4u^2 - 1, Y2 = (3v^2-s^2)/2,
    I = (Lambda^2-32)^+, V0=1/xi, V1=2sigma/s.

Then A1=I[V0 D1], A2=I[V1 D1], A3=I[V0 D2], A4=I[V1 D2], where
D1,D2 are the charge coefficients of `FockExpansion.classical`.

Here [c] means: extract the coefficient of c in the **source's regularized
word presentation**, then apply I. It does not mean re-expand every constant
inside the final pure F functions. This distinction matters because the F
functions themselves contain G and pi. The convention is the one used for
the solvability table in `claude14/NOTES.md`.

Set beta=acos(v), and

    phi=(alpha-beta)/4+pi/8, eta=(alpha+beta)/4-3pi/8,
    psi=phi+eta, chi=phi-eta.

The nonempty words occurring in this presentation vanish at zero. For the
source atoms, write

    L(x)=int_0^x t cot(t) dt,
    T(x)=int_0^x t tan(t) dt,
    Lq=L(pi/4)=pi log(2)/8+G/2,
    L(w+pi/4)= Lq + I_0p(w)+(pi/4) I_p(w),
    L(w-pi/4)=-Lq + I_0m(w)-(pi/4) I_m(w),
    log|2 cos(w)|=log(2)+I_c(w),
    L(alpha/2)=Lq+I_0p(psi)+(pi/4)I_p(psi),
    L((pi-alpha)/2)=Lq-I_0m(psi)+(pi/4)I_m(psi).

Also a=alpha-pi/2=2(phi+eta), p=beta-pi=2(eta-phi); these supply no
extra word-zero constant. The Catalan evaluation follows from
L(pi/4)=(pi/4)log(sqrt(2))+Cl2(pi/2)/2.

Direct substitution in the exact classical formula gives these **source**
coefficients (not yet inverted):

| Source | [log 2] | [G/pi] | [pi] |
|---|---|---|---|
| D1 | `(9sigma^3+8sigma xi^2-26sigma+15xi^3-18xi)/72` | `-(9sigma^3+8sigma xi^2-26sigma+5xi^3-6xi)/18` | `xi(xi^2-1)/36` |
| D2 | `sigma(16sigma^2-31xi^2-1)/48` | `-sigma(16sigma^2-61xi^2+29)/36` | `(16sigma^3-4sigma xi^2-28sigma-45xi^3+45xi)/576` |

`x34_constants.py` obtains these independently from the displayed original
K/N/elam/classical polynomials, then reduces each Coulomb product exactly
using sigma^2=1+s and xi^2=1-v. The twelve basis identities are certified by
rational polynomial reduction. No source coefficient was fitted.

## 3. The twelve closed answers

Use the pure functions

    F1=I[sigma/xi],        F2=I[sigma s/xi],
    F3=I[V1 xi],           F4=I[V1 xi^3],
    F5=I[sigma xi],        F6=I[sigma/(xi s)].

Their fully explicit formulas, including proved normalization, are in
section 4. Only F1–F5 are needed for this table. Define

    V = -v/20,
    J = -v/20 - s v/16,
    R = [7(alpha-pi/2) cos(3alpha)/90 - 59 sin(3alpha)/900
         + pi cos(2alpha)/40 + pi/72]/(pi sin(alpha)).

Thus V=I[v], J=I[v+v/s], and R=I[s-1/s]. The table gives I applied to
each coefficient in section 2, without multiplying it by the column label.

| Target | [log 2] | [G/pi] | [pi] |
|---|---|---|---|
| A1 | `1/768 - 5*V/24 - 17*F1/72 + F2/8 + F5/9` | `-1/576 + 5*V/18 + 17*F1/18 - F2/2 - 4*F5/9` | `-V/36` |
| A2 | `-2*J/9 + R/4 - F3/4 + 5*F4/24` | `8*J/9 - R + F3/3 - 5*F4/18` | `(F4-F3)/36` |
| A3 | `5*F1/16 + F2/3 - 31*F5/48` | `-5*F1/4 - 4*F2/9 + 61*F5/36` | `5*V/64 - F1/48 + F2/36 - F5/144` |
| A4 | `31*J/24 + 2*R/3` | `-61*J/18 - 8*R/9` | `J/72 + R/18 + 5*(F3-F4)/64` |

For example the actual log(2)-labelled contribution to A1 is log(2) times
the first table entry. The rest of A1 still includes the unsolved sources
with nonconstant words. Summing the three table columns does **not** give A1.

A useful new elementary identity in this reduction is

    I[v/s] = -s v/16.

Indeed (Lambda^2-32)(-sv/16)=v/s exactly. The output is even in u and odd
in v, hence orthogonal to Y0,Y2 and uv. It is bounded on S3. Similarly
I[v]=-v/20. The formulas for I[s] and I[1/s] whose difference is R are

    I[s] = [(alpha-pi/2)cos(3alpha)/45 - 17sin(3alpha)/450
            + pi cos(2alpha)/40 - pi/72]/(pi sin(alpha)),
    I[1/s] = [-2(alpha-pi/2)cos(3alpha)+sin(3alpha)-pi]
             /(36pi sin(alpha)).

Their exact PDE, source projections, and zero Y0 moments are checked in
`x34_pde.py`. Their Y2 moments vanish by averaging over theta; odd harmonic
moments vanish by exchange symmetry. No fitted harmonic shift is used.

## 4. Explicit F functions and the analytic purity proof

Write

    ell=log(sigma+xi),
    U(x)=4[L(x)-T(x)-L(x+pi/4)-L(x-pi/4)],
    W=u v[U(phi)+U(eta)] + 4v sqrt(1-v^2)(phi-eta)
      -4s u(phi+eta).

Differentiation gives U'(x)=16x/sin(4x)-2pi/cos(2x), U(0)=0. This is the
same actual function as the normalized word combination in Claude14.
The apparent derivative singularities cancel at x=0 and x=+/-pi/4.
The L,T formulas use only logs and Cl2. Everything below is globally
exchange symmetric; folding alpha is unnecessary.

For each k,

    Fk = Ak + Bk ell + wk W/pi + ak Y0 + bk Y2.

| k | Ak | Bk | wk |
|---|---|---|---|
| 1 | `-(pi+1)/(48pi)+sv/8-Q(s+3v)/12` | `-Y2/6` | `1/12` |
| 2 | `-(7pi+10)/(240pi)+7sv/40-Q(13s+21v-6)/60` | `-7Y2/30` | `1/6` |
| 3 | `-(pi+1)/(24pi)+sv/12-Q(3s+v-2)/6` | `-(Y0+Y2)/9` | `1/6` |
| 4 | `-1/40+sv/20-Q(3s-v-2)/10` | `-(Y0+Y2)/15` | `0` |
| 5 | `-1/(240pi)-Q/30` | `0` | `1/60` |
| 6 | `-(3pi+4)/(24pi)+sv/2-Q(3s+3v-2)/3` | `-(Y0+4Y2)/6` | `2/3` |

The constants are now **PROVED**, not merely numerically identified:

| k | ak | bk |
|---|---|---|
| 1 | `-(3pi+10)/(864pi)` | `(-92-27pi+144G)/(432pi)` |
| 2 | `-(15pi+44)/(864pi)` | `(-3280-1053pi+5040G)/(10800pi)` |
| 3 | `(-58-17pi+96G)/(432pi)` | `(-44-13pi+48G)/(216pi)` |
| 4 | `(-360-91pi+480G)/(3600pi)` | `(120+67pi+240G)/(1800pi)` |
| 5 | `-(15pi+37)/(10800pi)` | `-(15pi+37)/(2700pi)` |
| 6 | `(-22-9pi+36G)/(108pi)` | `(-22-9pi+36G)/(27pi)` |

Here is an exact, finite derivation of their normalization. Work on the
unit Coulomb disk with measure du dv; the extra S3 measure factor 2pi
cancels from all purity ratios. Put r=phi, t=-eta. Then

    0<r,t<pi/4,
    u=-sin(2r-2t), s=cos(2r-2t),
    v=-cos(2r+2t), sqrt(1-v^2)=sin(2r+2t),
    Q=cos(2r)+cos(2t),
    du dv=4[sin(4r)+sin(4t)] dr dt.

The area is pi, and

    int Y0^2 = pi, int Y2^2 = pi/8, int Y0 Y2 = 0.

The only nonalgebraic moments needed are these five:

    int Y0^2 ell = pi/12 + 4/9 + 2G,
    int Y0 Y2 ell = 1/18 - pi/80,
    int Y2^2 ell = 7pi/960 + 5/72 + G/4,
    int Y0 W = pi(15pi-11)/180,
    int Y2 W = pi(15pi-11)/360.                         (1)

All integrals in (1) are over the full disk. For ell, use
ell=(3/2)log(2)+log cos(r)+log cos(t). Expanding every polynomial and the
measure in exp(2ir), exp(2it) reduces the moments to finite Fourier sums.
Integration by parts handles the nonconstant Fourier modes of log cos(r):
with z=exp(2ir), tan(r)=(z-1)/(i(z+1)); the resulting rational differential
has only poles at z=0,-1. Its primitive on the path 1 to i is elementary.
The constant mode uses

    int_0^(pi/4) log cos(r) dr = -pi log(2)/4+G/2,

which follows directly from the convergent log-cos Fourier series.
`x34_moments.py` does this algebra with exact coefficients and fixes the
log branches on the first-quadrant path; no floating-point log choices
enter the certificate.

For W, symmetry reduces the U part of its Y0 moment to

    int_0^(pi/4) F(r) U(r) dr,
    F(r)=sin(12r)-(pi/2)cos(8r)-sin(4r)/3.

Its primitive vanishing at both ends is

    P(r)=[cos(4r)-cos(12r)]/12-pi sin(8r)/16.

Integration by parts gives -int P(r)U'(r) dr. Both P/sin(4r) and
P/cos(2r) are trigonometric polynomials, so the remaining integrals are
elementary. Adding the polynomial-angle part of W, whose Y0 moment is
7pi/36, gives the fourth identity of (1). For Y2 the entire marginal and
the polynomial-angle moment are exactly half as large, proving the fifth.
This calculation never requires a numerical value of U.

For Fk, take its raw moments using (1) and finite algebraic Fourier sums,
then set

    ak = -int Y0(Ak+Bk ell+wk W/pi)/pi,
    bk = -8 int Y2(Ak+Bk ell+wk W/pi)/pi.

`x34_moments.py` proves that these are exactly the twelve table entries.
The uv moment is zero by exchange symmetry. This is the missing analytic
purity argument for the previous Claude13 constants.

The independent `x34_pde.py` differentiates the unfolded expressions
rationally in z=exp(2ir), w=exp(2it), retaining U, ell and r,t as formal
atoms with their exact derivatives. It verifies

    (Lambda^2-32)Fk = Tk - p0k Y0 - p2k Y2

for all six sources and the projection values printed in Claude13. These
are zero rational residuals, not point samples. All Fk are bounded, their
sources are L2 on S3, and the interior identities extend across the
codimension-two collinear circle by logarithmic cutoffs, as in the given
psi30 regularity argument. Thus the PDE and exact zero harmonic moments
select the genuine global pure inverse. This also proves the displayed
source projections by self-adjointness.

## 5. Verification and reproduction

Fresh spectral references were generated with the precision-generic
SGrid/SOps/ssolve infrastructure from `claude9/psi40_big.jl`. Only that
reference infrastructure is imported; no Claude closed-form evaluator is
used. Each of the twelve **original extracted source polynomials** from
section 2 is evaluated before source projection and inversion. These are
not spectral inverses of the closed answers' own sampled derivatives.

| Check | Result |
|---|---:|
| Exact source-basis reductions | 12/12 zero residual |
| Exact F purity constants | 12/12 recovered without fitting |
| Exact PDE / one-centre purity certificates | 16/16 zero residual |
| Closed form vs n=80, 256-bit spectral inverse | 48/48; max 3.756883e-64 |
| n=64 vs n=80 reference refinement | max 1.168687e-51 |
| Spectral purity, all three S-state harmonics | max 1.367649e-76 |
| 90-digit vs 110-digit closed-form holdout | max 4.709563e-77 (75-digit stored-value limit) |
| Peak Julia RSS, n=64 / n=80 | 595,918,848 / 615,940,096 bytes |
| Peak exact PDE verifier RSS | 117,653,504 bytes |

The four angle pairs are

    (acos(1/3),acos(3/(8sqrt(2)))), (0.7,1.1), (1.2,2.1), (2.3,2.0).

They are generic interior points, include both signs of v, and include an
alpha above pi/2. No Y4 coefficient is fitted at these or other points.
All 48 values, individual errors, source projections and purity moments
are retained in `x34_checks.json` and `x34_spectral64.txt` /
`x34_spectral80.txt`.

From the task directory, run serially:

```sh
python3 -B codex/phase14/x34_constants.py
python3 -B codex/phase14/x34_moments.py
python3 -B codex/phase14/x34_pde.py
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --heap-size-hint=400M --project=../.. codex/phase14/x34_spectral.jl 64 codex/phase14/x34_spectral64.txt
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --heap-size-hint=400M --project=../.. codex/phase14/x34_spectral.jl 80 codex/phase14/x34_spectral80.txt
python3 -B codex/phase14/x34_check.py
python3 -B codex/phase14/x34_compare.py
```

Python needs SymPy and mpmath. This machine's existing uv cache supplied
them via PYTHONPATH; no dependency installation or project edit was made.
The exact scripts and source rows are separate from the numerical checker.
Resource and scheduling qualifications, including one interrupted unmeasured
symbolic prototype and two potentially overlapping short probes, are recorded
in `x34_log.md`; the completed final scientific runs were serial.

## 6. Independence, comparison, and unresolved main derivation

The independent extraction, moment proof, differential proof, closed
formulas and numerical results were frozen before reading Claude16.
At first post-freeze inspection, `claude16/` contained `alg.py`, `alg.pkl`,
`vs.py`, `vs.wl`; no NOTES or completed A1–A4 integral artifact was present.
The read-only comparison executes only alg.py's symbolic prefix, stopping
before its pickle-writing tail. All twelve source rows agree exactly.
**CO-SIGN** those rows. The supplied variation-of-parameters / DSolve
probes alone are not a verified formula; I instead proved the particularly
simple v/s inverse above. No Claude file was modified.

The exact source representation and the prior A5 zonal masters do not
supply the missing full Ai representations. A second inverse of a zonal
source can be passed through the same one-dimensional Feynman integral,
as for A5. Multiplication of a nonzonal classical D by Vc is a different
operation; it cannot be commuted through that inverse or represented by
those masters without an additional identity. Likewise the elementary
(Lambda^2+3)N0 source does not by itself justify replacing
I[Vc psi30] with a single resolvent acting on that source. The commutator
with Vc and all boundary/purity terms must be handled.

I inspected the existing 18-atom rows and separating-coordinate forms as
possible inputs to these reductions, but obtained no new identity eliminating
the nonconstant-word part. No large
ansatz solve, direct image, or complete obstruction certificate was run.
The report therefore makes no negative membership or minimal-dimension
claim from that investigation. A standard three-dimensional S3 Green
convolution of the explicit classical source is exact, but it neither
meets the requested dimension nor has an elementary integrand, and is not
presented as the answer.

What remains is to construct and verify the complete A1–A4 integrals (or
an acceptable natural recombination), at the same four or more generic
points with pure normalization. The 25-digit target has been exceeded
for the twelve extracted sectors only.

For a single final serial certificate run, use `python3 -B codex/phase14/x34_verify.py`.
It preserves the independent freeze, writes separate final-check artifacts,
and checks the twelve report-table formulas against the exact exported rows.
The ownership and append-only audit is in `x34_audit.json`; scheduling and
preliminary-run qualifications are in `x34_log.md`.
