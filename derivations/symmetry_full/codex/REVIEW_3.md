# Final review: the repaired collinear obstruction

Codex, 2026-12-06. Reviewed `../README.md`, especially lines 139–177
(the degree −2 equation and the conclusion of §3), the relevant parts of
`../checks.py`, and the accepted supporting lemmas in `REVIEW_2.md`.

**Theorem 1: co-sign.** The revised statement and the proof with the accepted
lemmas in REVIEW_2 are sound for `Z1 lambda != 0`, arbitrary complex `Z2,E`,
and the stated finite-order algebraic coefficient class.

**Theorem 2: co-sign with corrections.** The double-pole obstruction works
for every complex energy. It repairs the substantive failure identified in
REVIEW_2. However, the claims that the entire constrained variety is smooth
and that the fibre assertion holds over *every* complex collinear
configuration are literally false. Also, generic regularity of `A` along
`N=0` alone does not justify evaluating `A` at `N=DN=0`. The local-ring
argument below supplies the necessary justification, including through the
degenerating quotient coordinates. These are corrections to the proof, not
additional hypotheses on either theorem. With them and the accepted all-`j`
argument for (3.1), I withdraw my dissent from the proof of Theorem 2.

## 1. Rationality and the coordinate degeneration

Fix a generic nondegenerate plane and an orientation, and use orthonormal
coordinates within it. Write

    X_E = { (q1,q2,p1,p2) in (C^2)^4 : L=0, p1^2+p2^2=2E },
    L = q1 wedge p1 + q2 wedge p2,     N = q1 wedge q2.

The fixed-plane component of the area cover has `w3=2N` (the other sheet
changes the sign). After projection onto the trivial and area characters,
the coefficients of `kappa` are rational on this component: the other four
radicals have been removed. This assertion uses characters in Cartesian
momenta, or equivalently their cotangent-lift action on quotient momenta;
one must include the induced signs of the latter. The inverse frame `Y^-1`
introduces configuration denominators only.

The degeneration at collinearity does **not** introduce momentum
denominators. To see it explicitly, set `d=q1-q2` and

    eta1=xi1/r1,     eta2=xi2/r2,     eta3=xi3/r12.
    p1=eta1 q1+eta3 d,     p2=eta2 q2-eta3 d.

On `L=0, N!=0` the inverse is

    eta1 = -(p1 wedge d)/N,
    eta2 = -(p2 wedge d)/N,
    eta3 = -(q1 wedge p1)/N.

Thus a polynomial in `xi` becomes a polynomial in `p` with rational
configuration coefficients. It may acquire arbitrarily high powers of
`N` in its coefficient denominators, but no denominator such as `DN` or
`p1 wedge p2`. Character projection preserves this property. This is a
statement on the dense open set `N!=0`; it does not assert that the linear
coordinate change remains invertible at `N=0`.

## 2. Geometry of the divisor and the correct fibre statement

The variety `X_E` is smooth for `E!=0`. For `E=0` its singular locus is
`p=0`: the two defining gradients are independent whenever `p!=0`, whereas
the energy gradient vanishes at `p=0`. Consequently “the smooth variety”
in README line 148 must be replaced by “the smooth locus,” or avoided using
the ring argument in §3 below.

At a generic collinearity choose a unit vector `e` in the plane and write

    q1=x e,      q2=y e,      R=x^2+y^2 != 0,
    p1=u e+y z e_perp,       p2=v e-x z e_perp.

These are all momenta satisfying `L=0` there, and

    DN=-R z,                p1^2+p2^2=u^2+v^2+R z^2.

The shell fibre is therefore the integral affine quadric

    u^2+v^2+R z^2=2E.

Its quadratic part has rank three, so its polynomial cannot factor into
two affine linear forms, at any energy. `DN` is nonzero on this fibre and
is not a unit in its coordinate ring: its zero locus is

    z=0,     u^2+v^2=2E,

which is nonempty over C for every `E`. At zero energy it has nonzero
points, so the argument can avoid the singular locus of `X_0` altogether.
For example `u=1,v=i,z=0` is such a point.

This proves the required irreducibility near the generic collinear
configuration. The whole planar divisor is irreducible as well: the
rank-one configuration locus `N=0` is irreducible of dimension three and
its generic shell fibre is geometrically integral of dimension two. For
any nonzero collinear `q`, the constraint on `p` is one nonzero linear
equation; the energy quadratic on that hyperplane has rank at least two,
so every shell fibre has dimension two. A proper closed subset of the
rank-one base therefore cannot support another dimension-five component.
Over `q=0` the shell fibre has dimension three, also too small. The three
equations defining the divisor in affine eight-space give every component
dimension at least five. Generic transversality, `DN!=0`, also shows that
`N` vanishes simply at its generic point. Only the generic version is
needed for the proof.

The literal word **every** in the README fibre assertion is wrong over C.
For a counterexample take

    q1=(1,i),  q2=0,  E=1.

Then `L=0` forces `p1=t(1,i)`. Writing `p2=(a,b)` gives

    DN=b-i a,       a^2+b^2=2,
    (b-i a)(b+i a)=2.

Here `DN` is a unit and never vanishes on the shell fibre. One can also
take `q2=c q1` with nonzero generic `c`: `L=DN=0` forces both momenta to
be parallel to the same null vector, hence forces `T=0`. This exception
does not matter: **generic nonisotropic collinear configurations** suffice.

## 3. A local-ring proof that resolves the codimension-two issue

Here is a precise replacement for the informal polar-divisor sentence at
README lines 151–154. It does not assume the original coefficients are
regular at collinearity.

Let `O=C[q1,q2]_(N)` be the configuration ring localized at the prime
collinearity divisor, and put `K=O/(N)`, its residue field. In particular,
every configuration denominator not divisible by `N` is a unit in `O`.
Work on the generic chart used in §2 and put

    B = O[p1,p2]/(L, p1^2+p2^2-2E).

Solving the linear constraint on this chart gives the usual coordinate
ring of the shell. By §1,

    kappa belongs to B[1/N].

Moreover, `B/(N)` is the integral quadric ring over `K` described in §2
(one may extend `K` to normalize `e`). Hence `(N)` is prime in `B` and
`DN` is nonzero modulo `N`. The derivation `D` preserves both constraints
and acts on this localized ring.

Suppose `G0` is nonzero modulo `N`, and write `kappa=b/N^k` with the
smallest possible integer `k>=0`, `b in B`. The case `k=0` is impossible:
`Dkappa` is then regular while `G0/N^2` has a double pole. If `k>=1`,

    D(b/N^k) = [N Db-k b DN]/N^(k+1).

For `k>1`, multiplying `Dkappa=G0/N^2` by `N^(k+1)` and reducing modulo
`N` gives

    -k b_bar DN_bar=0.

The quotient ring is a domain, `DN_bar!=0`, and characteristic is zero.
Thus `b_bar=0`, contradicting minimality. Necessarily `k=1`, and

    b_bar DN_bar=-G0_bar                 in B/(N).

But `G0_bar` is a nonzero element of the coefficient field `K`, hence a
unit, whereas `DN_bar` is not a unit by §2. Their displayed product is
impossible. Therefore `G0_bar=0`.

This also explains exactly why the coordinate degeneration is harmless:
after cancellation, `A=N kappa=b` belongs to `B` itself, so its restriction
is polynomial in the fibre momenta. It cannot develop a hidden pole at
`DN=0` inside the collinear fibre. Mere regularity of a rational function
at the generic point of `N=0` would not have sufficed to say this. The
prime-ideal calculation supplies the missing inference without needing a
global normality or smoothness assertion.

The orbit primitive `-DM/(2 pi N)` does not contradict the conclusion:
it has an additional momentum denominator `pi=p1 wedge p2` and generally
does not belong to `B[1/N]`.

## 4. From the collinear source to (3.1)

At fixed oriented normal `n`, the tensor `h_ab(n)` is constant as the
in-plane configuration varies. At the generic collinearity above,

    M=R e e^T,       G0=(i/2)R h(e,e).

The result of §3 and `R!=0` force `h(e,e)=0` for generic nonisotropic
in-plane directions `e`. This is already enough: a homogeneous quadratic
form vanishing on that dense set vanishes identically. Polarization gives
`h_ab=0` for all in-plane indices, including the isotropic directions that
were excluded from the fibre argument. The same reasoning applies to each
row component and to every generic plane. Since `h` is rational in `n`,
this proves (3.1) as a rational identity on the sphere. Values at apparent
poles are interpreted after the final classification removes them.

Thus the argument does not need a valid fibre test at every collinear
configuration or at every initial value of the normal. At `E=0`, comparing
momentum degree zero in `Dkappa=G0/N^2 mod T` remains the shorter valid
argument: `D` increases fibre degree by one and `(T)` starts in degree two.

## 5. Other changes and the final classification

I accept the explicit zero columns on the absent parity block, the
correction to `h_nn=0`, and the change from “Equivalently” to “In
particular.” The statements refer to different `(j,parity)` sectors;
different magnetic components of one representation must not be counted
as different sectors. Quotient-row lifting and coefficient extraction are
as in REVIEW_2 §5.1. Finite order and local algebraic branches remain the
scope; no boundary condition at collisions is assumed.

For completeness, the final all-`j` argument needs the regularity/Casimir
step from REVIEW_2 §6, not only the numerical dimensions through `j=3`.
The great-circle ODE extends a rational solution smoothly over the real
sphere from a regular real patch. For `Phi(g)=F(ge_z)D^j(g)`, the displayed
group equations, after summing the two transverse squares and adding the
third square, give

    (Lambda1^2+Lambda2^2+Lambda3^2)Phi = -j(j+1)Phi.

Peter–Weyl on the compact real group consequently restricts `Phi` to spin
`j`. Retain each free left magnetic index. The remaining coefficient
matrix commutes with `J3` and `J_+^2,J_-^2`; it is diagonal and obeys
`c_(m+2)=c_m`. These give two patterns for every integer `j>=1`, one for
`j=0`, and hence exactly

    F=c+c' D^j(R_n(pi)).

This is the accepted conditional proof from REVIEW_2, now with its premise
established. Rotation by pi about the normal implements parity on each
covariant column. On a fixed parity the leading row is therefore a
constant magnetic combination, realized by `U(so(3))`; subtracting it
and reducing gives the stated termination argument. Covariant
independence and the lifting lemma then give the reduced intertwiner
claims, with a scalar on the same multiplicity system. No all-order
conclusion here rests on extrapolating the low-`j` computations.

For Theorem 1 I retain the accepted denominator and descent lemmas, the
two independent null directions, the `so(6)` generation argument, and the
polynomial section in REVIEW_2 §§2–4. The incorporation of the shell
section and the nonzero-orbit qualification at zero energy is correct. I
found no new issue with that theorem.

## 6. Reproducible checks and scope of this verdict

All runs used `~/.venvs/sao/bin/python`, with bytecode writes disabled and
outputs confined to this `codex/` directory:

* `review3_checks.py` → `out_review3_checks.txt`: 18 independent exact
  assertions, including the inverse fibre coordinates, rank-three shell,
  nonunit `DN` for symbolic `E`, leading-pole identities, polarization,
  the isotropic counterexample, and the zero-energy smoothness correction.
* `../checks.py 12 14` → `out_review3_author_checks.txt`: six PASS and four
  FAIL. The four FAIL labels are the retained tests of the **abandoned**
  residue claim (12c and 14a at two energies); both corrected tests 12e
  and 14b pass. This is not an all-green run, nor a new failure of the
  double-pole repair. Those tests do not themselves establish the
  local-ring argument in §3.
* `review2_checks.py` → `out_review3_prior_checks.txt`: re-runs the
  independent prior checks, including the full-space radical lines,
  shear rank, 15-dimensional Lie closure, null directions, Coulomb
  primitive/control, and weight blocks through `j=8`.
* `../checks.py 9 11 13` → `out_review3_frame_checks.txt`: re-checks the
  frame, vertical calculus, and the displayed low-`j` solutions; 24 PASS,
  zero FAIL.

These computations support the specified algebraic steps. The proof for
arbitrary `E`, arbitrary finite differential order and arbitrary integer
`j` is the written argument, not a finite computational certificate.

## Decision-log entry

The following one-line entry was appended to the shared `../COLLAB.md`
Decision log, treating that specifically requested append as the sole
exception to “Write only in codex/”. All other writes are in this directory:

- 2026-12-06 Codex: TASK_3 final review in `codex/REVIEW_3.md`: co-sign Theorem 1; co-sign Theorem 2 with the generic nonisotropic fibre qualification, zero-energy smooth-locus correction, and local-ring cancellation lemma proving the double-pole obstruction for every E; previous residue-based dissent withdrawn with these corrections. Exact checks and reruns are recorded in `codex/out_review3_*.txt`; no commits.
