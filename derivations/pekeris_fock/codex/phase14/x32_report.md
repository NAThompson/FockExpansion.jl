# TASK_codex_32 — six order-four harmonic constants

2026-11-09. All deliverables are `codex/phase14/x32_*`; shared notes were
appended to `COLLAB.md`. No commits or repository source edits.

**Result:** compact closed-form candidates for **all six** constants, using
only π, log 2, Catalan's constant G, and ζ(3). They satisfy the stipulated
PSLQ chance cap and a positive control. A method independent of the spectral
chain gives all six numbers beyond 295 absolute decimal places.

**Status:** the numerical values are **VERIFIED**; the six closed-form
equalities below are **CONJ**. The auxiliary kernels, harmonic norms, and
self-adjoint integral reduction are **PROVED**, with exact algebra checked
by `x32_symbolic.py`. An analytic evaluation of the remaining χ integrals,
and hence an analytic proof of the six equalities, is **OPEN**. Numerical
agreement, however extensive, is not being called that proof.

## Closed-form candidates

Set $P=\pi$, $L=\log 2$, $G=\operatorname{Catalan}$, and
$T=\zeta(3)$. The normalization is precisely that of `PSI41_HARMONIC`:
$Y_0=4\cos^2\alpha-1$, $Y_2=\sin^2\alpha P_2(\cos\theta)$, and the
coefficients are the **total** projections of ψ₄₁, with E=a₂₁=0.

\[
\begin{aligned}
c_{0,1}&=\frac{206-71P-2P^2}{8640P},\\
c_{2,1}&=\frac{416-152P-8P^2+9P^3}{8640P},\\[2pt]
c_{0,2}&=\frac{-31664+7072P-400P^2-120P^3+45P^4
 -6720PL+1920P^2L+26880G-5760PG+8400T}{129600P^2},\\
c_{2,2}&=\frac{-13432+1956P+535P^2-90P^3-45P^4
 -3360PL+960P^2L+13440G-2880PG+4200T}{16200P^2},\\[2pt]
c_{0,3}&=\frac{88-84P+3P^3+48PG-42T}{2160P},\\
c_{2,3}&=\frac{3668-2454P+144P^2+15P^3+1728PL
 -2304G+240PG-210T}{10800P}.
\end{aligned}
\]

All six equalities: **CONJ**, with independent quadrature verification below.
In particular, the Z² coefficients require multiplication by π² in the
successful identification; a π scaling alone did not identify them.

Rounded independent numerical values (70 significant digits):

| Coefficient | Value |
|---|---|
| c₀,₁ | −0.001355480179782257886590876881606838959513537587231730874758211045410897 |
| c₂,₁ | 0.005105394795548935303416731835483945180198653324794679910645812257467593 |
| c₀,₂ | 0.003059320401768467048418370889604556557927954096585738861186441703989965 |
| c₂,₂ | −0.005367956424407867206917221660336362584215419002327242254347847464545442 |
| c₀,₃ | 0.0007019049419625061573803482314023336509601153881682257435806264348008067 |
| c₂,₃ | −0.001900348776668462426260990499917263275843617963539729832852722110784294 |

`x32_results.json` contains the longer values, formula errors, input hashes,
PSLQ caps, and comparison errors.

## Independent derivation of the quadratures

Write $u=\cos\alpha$, $v=\sin\alpha\cos\theta$. The angular measure in
the task becomes $du\,dv$ on $u^2+v^2\leq1$; the suppressed azimuthal
factor cancels from all projections. On these invariant functions,

\[
\Delta_{S^3}=(1-u^2)\partial_{uu}+(1-v^2)\partial_{vv}
 -2uv\partial_{uv}-3u\partial_u-3v\partial_v,
\qquad L_k=-4\Delta_{S^3}-k(k+4).
\]

Exact disk moments give $N_0=\langle Y_0,Y_0\rangle=\pi$,
$N_2=\pi/8$, and zero cross product. These identities are checked by
rational gamma-function moments in `x32_symbolic.py`.

Let $A(t)=\pi-\arccos t$, and define

\[
\begin{aligned}
q(t)&=-\frac{(5t+1)\sqrt{1-t}}{12}
 +\frac{A(t)(4t^2+2t-1)}{20\sqrt{1+t}},\\
b(t)&=-\frac{(7t+10)\sqrt{1-t}}{240(1+t)^2}
 +\frac{A(t)(4t^2+10t+7)}{80(1+t)^{5/2}}.
\end{aligned}
\]

**PROVED:**

\[
\begin{aligned}
[-4((1-t^2)\partial_t^2-3t\partial_t)-21]q
 &=\frac{4t^2-1}{\sqrt{1-t}},\\
[-4((1-t^2)\partial_t^2-7t\partial_t-8)-21]b
 &=\frac1{\sqrt{1-t}}.
\end{aligned}
\]

These are elementary half-integer-frequency ODEs. For example, setting
$t=\cos\gamma$, $W=\sin\gamma\,q$, makes the first equation

\[
W''+\frac{25}4W=-\frac{\sqrt2}4
 [\cos(\gamma/2)+\cos(3\gamma/2)+\cos(5\gamma/2)].
\]

Imposing $W(0)=W(\pi)=0$ gives q above. One can obtain b by twice
differentiating

\[
K(t)=\frac{\sqrt{1-t}(5t-2)}{36}
 +\frac{A(t)(4t^2+2t-1)}{60\sqrt{1+t}},
\qquad L_3K=\frac43(1-t)^{3/2}.
\]

The derivative shifts the radial operator to the transverse degree-two
operator. All four identities, including $K''=b$, are checked exactly in
the rational algebra with $r^2=1-t$, $p^2=1+t$, and $A'=1/(rp)$.
The apparent poles at t=−1 cancel; the solutions are regular there.

Put $H_v=u^2-(1-v^2)/3$, $H_u=v^2-(1-u^2)/3$. With

\[
v_0=(1-v)^{-1/2},\qquad
v_1=\sqrt2[(1-u)^{-1/2}+(1+u)^{-1/2}],\qquad V=v_0-Zv_1,
\]

the four required auxiliary solutions are

\[
\begin{array}{ll}
g_{A,0}=-q(v)/3+4H_vb(v),&
g_{A,2}=q(v)/3+H_vb(v)/2,\\
g_{B,0}=\sqrt2[q(u)+q(-u)],&
g_{B,2}=3\sqrt2H_u[b(u)+b(-u)]/2.
\end{array}
\]

**PROVED:** $L_3g_{A,l}=v_0Y_l$, $L_3g_{B,l}=v_1Y_l$. The
decompositions follow from $Y_0=-(4v^2-1)/3+4H_v$,
$Y_2=(4v^2-1)/3+H_v/2$, and

\[
\Delta_{S^3}(H_v f(v))
 =H_v[(1-v^2)f''-7vf'-8f].
\]

For the source, write 

\[
\begin{gathered}
\xi=\sqrt{1-v},\quad s=\sqrt{1-u^2},\quad\sigma=\sqrt{1+s},\\
p_0=1/12,\quad p_1=\chi-\sigma\xi/3-(P+4)v/(9P),\quad
p_2=1/3+s/2,\\
r_1=(P-2)\xi(5\xi^2-6)/(36P),\qquad
r_2=(P-2)\sigma v/(6P),\\
h_0=-2v_0p_0,\quad
h_1=10r_1-2v_0p_1+2v_1p_0,\\
h_2=10r_2-2v_0p_2+2v_1p_1,\quad h_3=2v_1p_2.
\end{gathered}
\]

Thus $L_3\psi_{30}^{(j)}=h_j$. Self-adjointness and the k=4 solvability
condition give, **exactly**,

\[
\begin{aligned}
6N_l c_{l,1}&=\langle g_{A,l},h_1\rangle-\langle g_{B,l},h_0\rangle,\\
6N_l c_{l,2}&=\langle g_{A,l},h_2\rangle-\langle g_{B,l},h_1\rangle
 -\langle Y_l,\psi_{42}^{(2)}\rangle,\\
6N_l c_{l,3}&=\langle g_{A,l},h_3\rangle-\langle g_{B,l},h_2\rangle.
\end{aligned}
\]

This is the independent method used for every reported number. The only
special-function evaluation inside the integrands is the known classical
Clausen representation of χ. No ψ₃₀ evaluator, elliptic-panel integrator,
spectral inverse, or spectral-chain result enters this computation.

For quadrature use $\beta=\arccos v$, $X=\alpha-\beta$,
$Y=\alpha+\beta$. The disk is the rectangle
$X\in[-\pi/2,\pi/2]$, $Y\in[\pi/2,3\pi/2]$, with measure
$\tfrac12\sin\alpha\sin\beta\,dX\,dY$. Tensor Gauss–Legendre rules
are constructed directly with BigFloat Newton iteration.

## Numerical evidence and integer relations

**VERIFIED:** the fresh full check used n=192 and n=224, both at 1024 bits.
The maximum absolute difference, including the two extra purity shifts,
was $6.955\times10^{-297}$. At n=224 every formula differs from an
independent mpmath evaluation by less than $10^{-300}$. This second
evaluation uses mpmath ζ(3); the Julia checker uses the convergent Apéry
binomial series. These refinements provide numerical convergence evidence,
not interval-certified error bounds.

The checker also verifies the two harmonic norms, ψ₂₀'s zero total v
projection, and four self-adjoint controls for each harmonic. The latter
use the entirely elementary sectors

\[
\psi_{30}^{(0)}=\xi(1+2v)/72,
\qquad \psi_{30}^{(3)}=-\sigma(2+5s)/36,
\]

and compare both auxiliary-centre evaluations with direct integrals.

The successful PSLQ searches used the following conservative bounds. n
includes the target. H here is the declared search bound, not merely the
height of the relation eventually found.

| Search | Supported digits | n | H | n log₁₀ H | Allowed maximum |
|---|---:|---:|---:|---:|---:|
| initial small basis | 145 | 9 | 10¹⁵ | 135 | 135 |
| initial weight-three basis | 145 | 14 | 10⁹ | 126 | 135 |
| extended Z² search and positive control | 215 | 22 | 10⁹ | 198 | 205 |
| extra purity-shift search | 215 | 11 | 10¹² | 132 | 205 |

The positive control is an exactly constructed number in the extended
basis; its nonzero target coefficient and expected relation were recovered.
The relations were obtained before the 1024-bit n=192/224 checks, which
therefore provide additional held-out precision. The two Z² relations have
actual height caps 112.48 and 92.61; the other four are smaller. The extended
basis included the suggested half-complex trilogarithm, but its coefficient
in both successful Z² relations was zero. Full search vectors, successful
and unsuccessful outcomes, are retained in the PSLQ JSON files.

**CO-SIGN numerical values:** own numbers were first recorded in
`x32_n24.txt`, `x32_n64.txt`, `x32_n96.txt`, and `x32_n144.txt`; only then
was `claude12/` read. No Claude executable was imported or run. The maximum
absolute discrepancies against the available independent spectral logs
are approximately 10⁻⁵⁰·⁶⁹ (n=64), 10⁻¹¹²·²⁶ (n=144), and
10⁻¹³⁶·⁸⁵ (n=176). Thus all six agree through more than 136 absolute
decimal places with the strongest available complete Claude log.
This co-sign concerns numerical values; it is not an analytic proof.

## Extra result: exact-form purity-shift candidates and a precision diagnosis

For the raw closed particular expression used in `src/fourth_order.jl`,
the two additions making ψ₄₁⁽²⁾ harmonic-free have candidates

\[
\begin{aligned}
a_h&=\frac{-638+99P+110P^2+1200G-600PG}{16200P^2},\\
b_h&=\frac{-1238+219P+200P^2+1200G-600PG}{4050P^2}.
\end{aligned}
\]

These equalities are **CONJ**, verified by the same n=192/224 refinement;
their numerical values are **VERIFIED**:

```
a_h = 0.0008210668495755653768026177690584351919173268335179407269444309841238398
b_h = 0.01992734793080898193145847731908975645795450490798821189347519145195989
```

**VERIFIED precision diagnosis:** these differ slightly from the stored
`PSI41_Z2_PURE` values. The cause is `c=sqrt(2)*sin(b/2)` in
`codex/phase9/x19_purity.jl:12`: `sqrt(2)` is evaluated in Float64 before
conversion to BigFloat. Reproducing exactly that conversion, while keeping
the same quadrature geometry, reproduces both stored values within
5×10⁻⁵¹. Replacing it in the independent experiment by a BigFloat square
root gives the new values. Stored minus corrected is approximately

```
a_h: -6.8264430061396044993147765477392794072694e-19
b_h: +3.5590567998519443605548631254566917881065e-18
```

This supersedes the 48-digit purity claim in my phase-nine report: that
convergence test converged to the Float64-perturbed integral. The present
source-comparison check also confirms the independent χ and raw ψ₄₁
transcriptions against the package at five points, below 4×10⁻¹¹⁶ and
6×10⁻¹¹⁷ respectively. Repository code and old reports were left untouched,
as required; the diagnosis and corrected values are recorded here and in
the append-only collaboration entry.

## Reproduction

Run from `derivations/pekeris_fock` using the repository Julia environment:

```sh
OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --startup-file=no --project=../.. codex/phase14/x32_check.jl
OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --startup-file=no --project=../.. codex/phase14/x32_check.jl --full
OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --startup-file=no --project=../.. codex/phase14/x32_sourcecheck.jl
python3 codex/phase14/x32_symbolic.py
python3 codex/phase14/x32_verify.py
```

The Python scripts need SymPy and/or mpmath. `x32_check.jl` performs fresh
quadratures; `x32_verify.py` audits the saved full-run output, independently
evaluates the formulas, checks every recorded PSLQ cap, and reads available
Claude comparison logs. PSLQ search scripts are also supplied for reruns.

The recorded full check completed in 56.77 s, peak resident memory
470,908,928 bytes, comfortably below 2 GB. Its 25.56 GiB figure is cumulative
allocation traffic, not resident memory. Earlier refinement logs and the
exploratory `x32_derive.*` projection calculations are retained as evidence;
the latter are not claimed as completed analytic evaluations.
