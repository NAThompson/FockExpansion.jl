# Independent TASK_1 result

**Verdict.** On generic complex phase space the mixed obstruction forces
**f = F(T,L), locally on an algebraic branch**. These symbols have the exact
integral F(T+V,L), so on T=E they give only F(E,L), modulo (T−E)k.
No additional generic survivor was found; the generic necessity below has an
exact rational certificate, not just numerical support. On the invariant
stratum **L=0**, the answer changes: **f(p)=F(T,n)** passes, where
n=(p1×p2)/sqrt((p1×p2)²). In particular every algebraic function of n survives
there, even to all orders. It generally fails off that stratum.

The six nontrivial requested candidates all fail on each of three generic
complex orbits; L_z, sqrt(L²), and T pass. The two-nucleus control is identically
exact. This is a classical, local, generic statement, not a theorem about
quantization, global single-valuedness, or mapping quantum S to P states.

## 1. Derivation and first-order check

All dot products below are **bilinear complex** dot products, without conjugation.
Set x=q1, z=q1−q2, v=p1−p2, e=x×p1, m=z×v and

    A = −(e×x)/(e² r1),    B = (m×z)/(m² r12),
    a=(A,0),              b=(B,−B).

Couplings are factored out: s1_1=Z1 a·g, s1_12=λ b·g,
where g=∂_p f at fixed L, and H=∂²_pp f at fixed L. Direct differentiation gives

    D a = (x/r1³,0) = ∂_q(V1/Z1),
    D b = (−z/r12³,z/r12³) = ∂_q(V12/λ).

Since both forces have zero total torque, their momentum directional derivatives
annihilate L. Thus the first-order primitives in TASK_1 are verified, including
their signs and arbitrary L dependence. Also Df(p,L)=0, and p1², p2², p1·p2
Poisson-commute with f(p,L), since they are rotational scalars. The general
first-order necessity reducing an arbitrary leading symbol to f(p,L) is used
as the given premise in TASK_1; I do not re-prove that reduction from an
unrestricted free-flow invariant.

For the mixed bracket, the terms differentiating g are exactly

    H(a,Db)+H(b,Da) = D[H(a,b)].

There are no mixed p/L Hessian terms: the force directions preserve L. Therefore

    R_mixed/(Z1 λ) = D[H(a,b)] + g·C(t)/y,
    y²=P(t)=Q1(t)Q12(t),    Q1=x(t)², Q12=z(t)².                 (1)

Here C has six components. The following explicit rational recipe is the
structural first-derivative-only formula used for every computation:

    A0=−e×x/e²,                    B0=m×z/m²,
    δe=−x×z,                      δm=z×x,
    a0'=−δe×x/e²+2(e·δe)(e×x)/(e²)²,
    b0'= δm×z/m²−2(m·δm)(m×z)/(m²)²,
    C=(a0'/Q12+b0'/Q1, −b0'/Q1).                              (2)

The primes here mean **force-direction momentum derivatives at fixed position**,
not t derivatives. Along a free orbit e,m are constant and x,z are affine in t.
Consequently the obstruction functional is simply

    P_gamma[f]=Z1 λ g·∮_gamma C(t)dt/y.                       (3)

The script verify.py checks (1) by direct momentum differentiation for a general
nonzero symmetric Hessian, independently of the contour integration. It also
checks both first-order derivatives and the energy identity

    (p1,p2)·C/y = −D(a·b).

## 2. Exact algebraic test and classification

The differential ω=g·C dt/y is odd under y→−y. At any of the four simple branch
points, its Laurent expansion in u=sqrt(t−root) has only even powers times du;
there is no residue. At the two points at infinity there can be opposite,
nonzero residues: these must not be omitted. If C=c1 t+O(1), the residue on the
sheet y~sqrt(p1² v²)t² is −g·c1/sqrt(p1² v²). The script residues.py evaluates
these explicitly; the six nontrivial candidates already have nonzero residues
on the reported generic orbits.

An exact primitive can be chosen odd, hence rational of the form F(t)/y.
There are no poles away from branch points; the pole order at a branch point
allows no finite pole in F. At infinity ω has at most a simple pole, which
forces **deg F≤2**. Thus exactness is equivalent to the finite polynomial identity

    2P F' − P'F = 2P (g·C),       F=F0+F1 t+F2 t².           (4)

This includes the residue conditions as well as both elliptic periods.
Allowing a further finite algebraic cover cannot evade it: the normalized trace
of an algebraic primitive would be a primitive on this curve.

`exactness.py` constructs (4) with exact rational arithmetic. For each orbit it
forms a 6×6 coefficient matrix A for 2PC and a 6×3 matrix B for the left side.
It eliminates F by K=NᵀA, where the columns of N span ker Bᵀ. No floating point
rank decision enters this certificate.

The explicit witness uses

    p1=(2,1,1),   p2=(−1,2,3/2),   qbase=(1,2,−1; 2,−1,3).

Let n0,n1,n2 be SymPy's rational nullspace basis of
[−[p1]× | −[p2]×]. Use the three positions

    q(j)=qbase+(j/3)n0+(j²/7)n1+(j³/11)n2,  j=0,1,2.

These have exactly the same p and L. Each single-orbit K has rank 3; stacking
them gives **rank 5**, with kernel precisely span{(p1,p2)}.
The 5×5 minor selected by rows (0,1,2,3,4), columns (0,1,2,3,4)
is nonzero: its rational determinant reduced modulo 1000003 is **628439**.
The code also checks that (p1,p2) is annihilated exactly.

**Why a witness proves the generic claim.** Choose a local rational nullspace
basis as p varies and allow qbase to vary. All these constraints are rational
in p,qbase; their nonzero minor stays nonzero on a Zariski open set. The map
qbase→L has rank three for independent p1,p2. Hence for generic (p,L), a
finite family at that same (p,L) forces g to be proportional to (p1,p2).
The reverse inclusion is always present by the energy identity. Thus

    ∂_p f = k(p,L) ∂_p T,

which integrates locally to f=F(T,L). Analytic continuation on an algebraic
branch gives the generic result throughout its connected regular domain.
This argument does not classify separate functions defined only on other
exceptional momentum or angular-momentum strata.

**Sufficiency and energy shell.** For algebraic F, the formal expansion of
F(T+V,L) has algebraic coefficients, solves all orders, and has mixed coefficient
F_TT V1 V12. On a regular energy-shell branch,
F(T,L)=F(E,L)+(T−E)k(T,L). This answers the attempted generic survivor search:
the exact jet kernel leaves none beyond the requested trivial class.

First-order D-invariant additions do not cancel this obstruction: their
next-order source contains only one Coulomb square-root character. Equation
(1) is in the joint-odd character (odd in each of r1,r12). A free-orbit invariant
is constant in t, so cannot supply that missing character. This argument uses
generic independent square roots, as does the elliptic calculation.

## 3. Numerical periods and jet dimensions

`independent.py` uses 65 decimal digits, and 1024 versus 2048 trapezoidal nodes.
It integrates closed ellipses enclosing root pairs (0,1) and (0,2), where roots
0,1 belong to Q1 and roots 2,3 to Q12. These cycles share one branch point in
their underlying cut paths and form independent elliptic cycles. The ellipses
have semiaxes 1.2 and ε in units of half the pair separation, with ε starting
at 0.5 and reduced to exclude the other roots. The square root is continued
between adjacent nodes; sheet closure is checked. Sheet reversal changes the
sign of a whole column and does not affect any conclusion.

The three initial data sets (the p's are real, q's complex) are:

| Orbit | q1 | q2 | p1 | p2 |
|---|---|---|---|---|
| 1 | (1+i/7,2,−1) | (2,−1+i/5,3) | (2,1,1) | (−1,2,3/2) |
| 2 | (2,−1,3+i/9) | (−1,3+i/8,1) | (1,−2,3) | (2,1,−1) |
| 3 | (−1,2+i/6,2) | (3+i/11,1,−2) | (3,1,−2) | (1,−2,2) |

Maximum changes in the six coefficient periods between resolutions are
8.1623608e−67, 5.7382285e−67, and 8.2101869e−68, respectively.
These are numerical convergence estimates, not rigorous interval error bounds.
All numbers below omit the common Z1λ factor; 25 significant digits are printed.
L_z and sqrt(L²) give exactly zero by the formula. Energy periods are below
2e−66. Full 45-digit values, inputs, cycle choices, and coefficient periods
are in periods.json; the terminal-style table is periods.txt.

| Orbit | f | Cycle A | Cycle B |
|---|---|---|---|
| 1 | p1_x | (0.0001133167038775150900748856 - 0.002982478021127099283622919j) | (0.007076123220012890418247125 + 0.01444484850850848924812695j) |
| 1 | p1_squared | (0.0005294063876904724547688325 - 0.01945977870894025178146703j) | (0.01112284197371736693971428 + 0.02281085101289303694033613j) |
| 1 | p1_dot_p2 | (-0.0006225752795862149993738669 + 0.01115883353233037005372722j) | (-0.02166397280875165077193365 - 0.05397330690529474713837672j) |
| 1 | normal_z | (-0.00004752606077377869686117322 + 0.0006744033441286625615945443j) | (-0.0009965185458116094459419541 + 0.000560403438273015037173864j) |
| 1 | Lz_p1x | (0.001022563892957862611527858 + 0.00003885144132943374516853221j) | (-0.004952519488631482027929239 + 0.002426099389718705286256157j) |
| 1 | p1_cross_L_x | (-0.0003948736623045860135808037 - 0.04942431119314034521072363j) | (0.04407770586035448128787438 - 0.1066748059830132493552637j) |
| 2 | p1_x | (0.000002532123600611758333838284 + 0.005806257469674003660762947j) | (-0.009621753551440012207700299 + 0.001882777875029261852513039j) |
| 2 | p1_squared | (-0.00009164640530075107402523459 + 0.01278379606728674388186666j) | (-0.007658501044902998038794794 - 0.00129710745954342629876307j) |
| 2 | p1_dot_p2 | (0.00006041363061301373284033801 + 0.003808764520942470433564509j) | (-0.00898548586473941139663107 + 0.007427590101443674568553955j) |
| 2 | normal_z | (-0.000006792347556332027116336055 + 0.001039951946038811776598404j) | (-0.001155211645968874845977524 - 0.001490606174428954568835007j) |
| 2 | Lz_p1x | (0.001426243131412383331852354 - 0.05806320772764018954721293j) | (0.09668822998315743754013125 - 0.01642234036243261547320531j) |
| 2 | p1_cross_L_x | (-0.001424287879582044436648813 + 0.02876829801259925715285505j) | (-0.02382314406210109588172252 - 0.05974825269517772262265592j) |
| 3 | p1_x | (0.0001850720250573099632596808 + 0.00192710610791813699198601j) | (-0.0008159561242385545433766227 - 0.00129954129863417714535877j) |
| 3 | p1_squared | (0.0009242648382637980526971931 + 0.01076470661304440236817995j) | (-0.009802980095615215242996978 - 0.0002400593958208870640132417j) |
| 3 | p1_dot_p2 | (0.0006426035782773797008727259 + 0.004918673149646785353273062j) | (0.0004744968801421392456981648 - 0.005834212043145727150955141j) |
| 3 | normal_z | (0.000004255781589961784416256901 - 0.00003032354004165242236701186j) | (0.00009245615709423511409193083 - 0.0002566522835706998260108118j) |
| 3 | Lz_p1x | (-0.00127707236813088244564507 - 0.02710567098248390195366301j) | (0.01053733485390737009907356 + 0.0187499119019502217691432j) |
| 3 | p1_cross_L_x | (0.0004349180770814723166791535 - 0.01377568579697271174232651j) | (0.007660949190499492560209422 - 0.02466143717938563787342633j) |

`jet_rank.py` also evaluates five free-orbit families at one fixed (p,L),
with two cycles each, using 60 digits and adaptive resolution doubling until
successive answers differ by less than 1e−30. The generic positions are q(j)
as above for j=0,…,4. For the planar test,

    q1=a p1+b p2, q2=b p1+d p2,
    a=(j+2)/3, b=(2j+1)/7, d=(j²+3)/5.

The stacked period matrices have singular values

    generic: 0.0416541990, 0.0151742273, 0.0113254257,
             0.00469155388, 0.000652026293, 2.04e−18;
    L=0:     33.8395487, 1.28969829, 0.0500447084,
             1.69e−15, 3.48e−16, 2.08e−16.

The singular-value calculation itself uses double precision after the
high-precision integration. Exactness ranks in §2 and §5 independently certify
the dimensions:

| Jet convention | Generic | L=0 |
|---|---:|---:|
| six momentum gradient slots, fixed L | 1 | 3 |
| full gradient, including 3 unrestricted L derivatives | 4 | 6 |
| full jet through order 2, including value, gradient, symmetric Hessian | 50 | 52 |

The last row uses 1+9+45=55 slots and imposes only this **pointwise mixed
obstruction**. Every Hessian slot and the value are invisible to periods.
It does not mean that an arbitrary such Hessian is compatible with a whole
function satisfying the constraints at all nearby points. On the energy shell
the surviving generic momentum direction is the trivial energy direction.

## 4. Two independent nuclei control

Replace the interaction by V2=−Z2/r2. Its coefficient vector is
c=(0,−(e2×q2)/(e2²r2)), with e2=q2×p2 and Dc=∂_q(V2/Z2).
The explicit derivative of a in the second nuclear force direction is zero,
and that of c in the first direction is zero, because of disjoint momentum
support. Total angular momentum remains fixed in both force directions.
Consequently the complete mixed source is identically

    R_12/(Z1 Z2) = H(a,Dc)+H(c,Da) = D[H(a,c)].

This is an algebraic primitive for every admissible f(p,L), not merely a
vanishing numerical period. Nonlinear f can have a nonzero source; it is the
obstruction that vanishes. This reflects the separation of the two Kepler
problems. The control holds also when the two radial quadratics define a
nonsingular elliptic curve; its genus alone does not produce an obstruction.

## 5. L=0: genuine restricted survivors

For independent p1,p2, L=0 forces both q1 and q2 into their momentum plane.
The C vectors in (2) are then in that plane, so both normal-gradient directions
(n,0) and (0,n) have **zero differential pointwise**. The energy direction has
an exact differential. These give a three-dimensional kernel.

`exactness.py` repeats the rational polynomial test at the first three planar
positions in §3. Each orbit already has exact constraint rank 3; the stacked
rank remains 3. Its kernel is exactly

    span{(p1,p2), (n,0), (0,n)}.

A 3×3 minor with rows (0,1,2) and columns (0,1,3) has determinant **491746**
modulo 1000003. The same nonzero-minor/open-set argument proves generic
necessity within the L=0 stratum. The kernel integrates locally to
**f(p)=F(T,n)**: its differential vanishes along every momentum variation
preserving T and the plane normal. This proves the claimed classification on
this stratum, away from p1×p2=0 and other singular loci.

The plane remains invariant under the full central-force dynamics. Its
normalized normal n is constant there (the unnormalized cross product may
change magnitude). Hence **F(T+V,n)** is an exact restricted integral.
An algebraic F(n) needs no corrections on L=0 at all. This is the requested
positive survivor, but only on that invariant stratum; the generic periods
for normal_z above show why its ordinary extension fails.

## 6. Verification, scope, and reproduction

Run from the repository root, using ~/.venvs/sao/bin/python:

    derivations/symmetry_pseudo/codex/independent.py
    derivations/symmetry_pseudo/codex/jet_rank.py
    derivations/symmetry_pseudo/codex/residues.py
    derivations/symmetry_pseudo/codex/exact_rank.py
    derivations/symmetry_pseudo/codex/exactness.py
    derivations/symmetry_pseudo/codex/verify.py

The first three scripts write JSON beside themselves. Captured text outputs
are periods.txt, jet_rank.txt, residues.txt, exact_rank.txt, exactness.txt, and
verification.txt. `debug_local.py` retains the local energy diagnostic used
to catch an initial contour bug: an uninflated ellipse had put branch points
on the integration path. Those failed values were discarded; all delivered
period data use contours strictly outside the enclosed roots.

**Proved algebraically:** formula (1), first-order primitives, the rational
exactness criterion, exact rational rank witnesses, the resulting generic local
classifications, sufficiency, planar survivors, and the two-nucleus control.
The rank certificates are reproducible finite rational calculations. Their
extension to generic points uses rational dependence and nonvanishing minors,
not an inference from the numerical SVD.

**Numerical:** individual elliptic periods, precision estimates, and SVD values.
No interval certification is claimed for those values.

**Not settled here:** separate integrals supported only on exceptional strata
other than L=0, analytic continuation through collisions or degeneracies,
global branch monodromy, and quantum or pseudodifferential operator statements.
The given first-order necessity is a premise, not an independently established
theorem in this report. No parent README or collaborator scripts were read.
No commits were made; unrelated working-tree files were left untouched.
