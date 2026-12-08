# What is new in the symmetry studies: literature review

Scope: `../symmetry`, `../symmetry_all_orders`, `../symmetry_logs`, `../symmetry_full`, `../symmetry_full_analytic`
(result 1), `../symmetry_pseudo` (result 2), `../symmetry_dressing` (result 3). Web search of 2026-12-08, four
parallel threads, about 230 web calls. Every entry says how much of the source was read: **[full]**, **[section]**
(the relevant theorem or section), **[abstract]**, **[snippet]** (search result only) or **[cited]** (seen only in
another paper's reference list; nothing is claimed about its content). Keys refer to `refs.bib`. "Not found" means
not found in this search, nothing more.

## Verdict

| our result | novelty | closest prior work | what differs |
|---|---|---|---|
| **1. Differential symmetries**: HS = RH ⇒ S = AH + P(L̂); no differential intertwiner between (L, parity) sectors | **apparently new** (as a theorem; the conclusion is folklore) | Method: Eastwood 2005 (symbols of symmetries of Δ are conformal Killing tensors); Nikitin 1991 (symmetry operators of any order, Schrödinger equation). Conclusion: only classical non-integrability (below) and unproved remarks ("non-integrability of the three-body Coulomb problem", Tanner–Richter–Rost 2000) | No prior theorem about operators commuting with or intertwining the helium operator was found, at any order. Prior classifications are for Δ alone, or second order with potential (Kalnins–Kress–Miller) |
| **2. Algebraic symbols; elliptic obstruction at order Z₁λ** | **apparently new** | Classical: Stuchi–López-Castillo–Almeida 2006 (classical helium is not integrable, Morales–Ramis); Przybylska–Maciejewski 2025 (planar charged three-body); Bruns/Julliard-Tosel (algebraic integrals, Newtonian). Structure: Knauf–Taimanov 2005 (asymptotic momenta analytic on scattering states, no global analytic integral) | Theirs: classical, complete Liouville integrability, integrals meromorphic near one particular orbit (or global algebraic integrals, finite masses, gravity). Ours: formal symbols at spatial infinity with ħ corrections, any single symbol, fixed nucleus, obstruction on a *free* orbit as an elliptic period |
| **2b. No intertwiner between different (E, Z, λ)** | **apparently new** | none found (Stäckel transform / coupling-constant metamorphosis is the positive counterpart) | — |
| **2, side remark** (`symmetry_all_orders` §5, Wannier Darboux point) | **known in substance** | Stuchi–López-Castillo–Almeida 2006; Almeida–López-Castillo–Stuchi 2003 | Must be cited, and compared (full text not read) |
| **3a. Leading logs ψ_{n+2p,p}[h] = R₂ᵖh/p!**, sub-leading Φ¹(R₂ᵖh)/p! | **partially known** | Liverts–Krivec 2022: ψ_{k,k/2} is a combination of harmonics Y_{k,l} fixed by projecting the level below; done case by case to k = 10; "for any arbitrarily large k". Abbott–Maslen 1987 §4.3: highest-power logs "to sixth order" (**not read**) | The one-step recursion is theirs. New: one fixed operator R₂, the p-th power with 1/p!, any harmonic seed (any L, parity), gauge independence, a proof |
| **3b. ψ₄₂, ψ₆₃, ψ₈₄** | **known** (published; ours agree exactly) | ψ₄₂: Abbott–Maslen 1987 via Liverts–Barnea 2015 eq. (19). ψ₆₃, ψ₈₄ (and ψ₇₃, ψ₉₄, ψ₁₀,₅): Liverts–Krivec 2022 | Ours are the same functions as polynomials in r1, r2, r12 |
| **3b. ψ₅₂** | **partially known** | Liverts–Krivec 2022 eqs. (18), (88)–(90): Z³ part closed, Z² part an infinite Legendre series ("we cannot sum the infinite series (88)") | Our Φ¹(ψ₄₂) is closed; it sums their series (checked numerically) |
| **3c. Only Z·λ pairs resonate** | **partially known** | Demkov–Ermolaev 1959: without e–e repulsion there are no logs, to all orders. Bartlett 1937: the power series fails at second order because of the e–e term [cited] | Not found stated: the pair-by-pair table (Z², λ², Z₁Z₂, E do not resonate), unequal charges, all seeds |
| **Monodromy framing** (N = ∂/∂ln ρ commutes with H; ln^p terms are log-free terms of other solutions; Mellin poles) | **framework known, application apparently new** | Demkov–Ermolaev 1959 ("generalization of … a regular singular point"); Leray 1984 ("extension du théorème de Fuchs", not read); Flad–Flad-Harutyunyan–Schulze 2020 (Mellin-symbol poles ↔ logs, for two-particle edges; triple point "left for future work") | b-calculus / Kondrat'ev facts are standard and must be cited as such; nobody found states N, the log ladder, or Proposition 2 for helium |

## A. Classical non-integrability

* **[StuchiLopezCastilloAlmeida2006]** J. Math. Phys. 47, 093506. [abstract, Crossref] "We give a proof of the
  nonintegrability of an important three-body problem in atomic physics": classical helium "in full dimension",
  completing the frozen-planet proof [AlmeidaLopezCastilloStuchi2003, snippet]; Morales-Ruiz–Ramis theorem through
  the Hessian of the homogeneous potential; computer-free for helium, extended to other two-electron atoms. Which
  Darboux point, and whether the nucleus is fixed: **statement not verified**. This is the paper our Wannier remark
  overlaps.
* **[PrzybylskaMaciejewski2025]** arXiv:2504.17302. [section] Theorem 1.1: the planar charged three-body problem
  (positive finite masses, V = −α₃/r₁₂ − α₂/r₂₃ − α₁/r₃₁, real αᵢ of any sign) "is not integrable in the Liouville
  sense" if at least two αᵢ are non-zero; integrals meromorphic in (r, p, ρ_ij). Collinear central configurations as
  Darboux points. Does not mention helium, a fixed nucleus, or Stuchi et al. Sequel for three charges on a line:
  [ShibayamaTakeguchi2026, bibliographic record only].
* **[MPY2007]** arXiv:nlin/0701057. [section] Thm 1.1 is the Morales–Ramis theorem *as recalled there*: Liouville
  integrability with meromorphic integrals ⇒ each (k, λᵢ) in a list; for k = −1, λ ∈ {1, 0, −2, −5, …} =
  {1 − m(m+1)/2}, i.e. 9 − 8λ an odd square. Hypotheses: V′(d) = d, diagonalizable Hessian, non-zero energy.
  Thm 1.2 (theirs): l commuting independent meromorphic integrals ⇒ at least l admissible pairs.
* **[JulliardTosel2000]** [snippet] Bruns: in the Newtonian (n+1)-body problem every first integral algebraic in
  positions, momenta and time is an algebraic function of the classical integrals. Coulomb charges of mixed sign
  and a fixed centre: **not verified** (a fixed nucleus changes the classical integrals, so it is not literally
  covered). Bruns 1887, Poincaré, Painlevé: not opened; cite through Julliard-Tosel.
* Gravitational three-body, differential Galois [all snippet]: [Tsygvintsev2003], [MaciejewskiPrzybylska2011],
  [Combot2012], [MPC2025]; [MoralesSimon2009, cited]. Method notes: [CombotAlgebraic] (1/r is algebraic, not
  meromorphic; Morales–Ramis still applies), [CombotOrder2] (a second-order variational condition for degree −1: the
  same "first order free, second order obstructs" pattern, about a homothetic orbit).
* Chaos literature. **[TannerRichterRost2000]** [section, text extract]: "The classical two-electron atom is neither
  integrable nor fully chaotic"; "The limit Z→1/4 is integrable (Richter et al., 1993)" on the Wannier ridge;
  Z = 1, 2 "exhibit a mixed regular and chaotic phase space". Assertions with numerical evidence, no proof.
  [Sano2004, abstract]: eZe "fully chaotic", "probably hyperbolic".
* **[KnaufTaimanov2005]** [section] n ≥ 3 Coulomb centres, high energy: "for arbitrary g > 1 independent integrals of
  Gevrey class g exist, no real-analytic … independent integral exists"; Prop. 1: Møller transformations and
  asymptotic momenta are real-analytic on the scattering states. One particle, classical, entropy obstruction.
* Quantum analogues of type: [KozlovTreschev2004, snippet] (polynomial quantum integrals for exponential
  potentials exist only if the system decouples); [Hietarinta1982, snippet] (quantum integrability does not follow
  from classical).

**Overlap with result 2.** None implies it. They obstruct complete integrability by integrals meromorphic near one
orbit of the classical system; result 2 excludes each single algebraic formal symbol, includes ħ, and has three
independent couplings with a fixed centre. No use of an elliptic period along a free orbit, and no "quantum Bruns
theorem", was found.

## B. Quantum symmetry operators

* **[Eastwood2005]** [section] ΔD = δΔ, modulo PΔ. Thm 1: any symmetry "is canonically equivalent to one whose
  symbol is a conformal Killing tensor"; Thm 3/Cor. 1 (ℝⁿ, n ≥ 3): the algebra is U(so(n+1,1)) modulo an explicit
  quadratic ideal. The paper does not say "Joseph ideal"; that is [EastwoodSombergSoucek2007, abstract].
  Our HS = RH is this definition with a potential.
* **[Nikitin1991]** [snippet; scanned PDF unreadable] "The complete set of symmetry operators of an arbitrary order
  associated with the Schrödinger equation is found". Whether potentials are covered: not verified.
  [FushchychNikitin1997], [Gundry2016]: snippets.
* **[MillerPostWinternitz2013]** [abstract], **[KKM4]** [abstract]: superintegrability, second-order symmetries;
  nondegenerate systems on conformally flat 3D spaces are Stäckel equivalent to constant-curvature ones. Framework
  for `../symmetry` (order ≤ 2); helium not treated.
* **[TME2017]** [full, by the repo; quote re-read] "The Cotton tensor … for this metric is nonzero, so the space is
  not conformally flat" — said of their metric (15): three **equal finite masses**, ρ_ij = r_ij². Repeated in
  [TME2017d]. `../symmetry/tme_check.py` finds Cotton = 0 for (15) as printed. Shape space as a cone over a sphere
  of radius ½: [Iwai1987, cited], [Montgomery2015, snippet].
* Approximate symmetries of doubly excited states — *not* exact, and never claimed to be: [Wulfman1973],
  [SinanogluHerrick1975] (O(4)×O(4) basis, K, T) [abstracts]; [HerrickKellman1980] supermultiplets [abstract];
  [Herrick1983], [Lin1986] reviews [records]; [FeaginBriggs1986] adiabatic molecular-orbital quantum numbers
  [abstract]. [ZacheChakraborty2013, section]: "The corresponding operators do not commute with the Hamiltonian."
  A verbatim "no exact symmetry beyond L, S, parity exists" was not found.
* so(4,2): [BarutKleinert1967, abstract], [Kibler2004, snippet] — hydrogen, a non-invariance algebra. No exact
  helium ladder, intertwiner or spectrum-generating algebra was found (Sturmian, Pekeris, SUSY literature not
  searched to the end).
* [Ambhire2024] (arXiv, unrefereed) [abstract] claims extra commuting quantities for three-body problems "verified"
  on helium; its group is for inverse-square forces.

## C. Scattering theory (the recalled statements, checked)

Source: **[DG97]** (author's PDF; pages read as images). Hypothesis (6.1.1): v^b(1 − Δ^b)⁻¹ compact — local
singularities allowed in the quantum chapters ("We will not do so in the classical case", p. 2); generalized N-body
framework, so fixed-nucleus helium fits (Coulomb satisfying the hypotheses is our check, not a quotation).

* **Thm 6.6.1** (gradient decay integrable, ~ ∇v = O(|x|^{−1−μ}), μ > 0): (i) "There exists s-C_∞-lim e^{itH}(x/t)
  e^{−itH} =: P⁺. The vector of commuting self-adjoint operators P⁺ is densely defined and commutes with the
  Hamiltonian H." (iii) 1_{{0}}(P⁺) = 1^{pp}(H) (after removal of the centre of mass). **So the recalled kernel
  statement is right.**
* **Thm 6.10.1**: σ(P⁺, H) = ⋃_a {(ξ_a, τ + ½ξ_a²) : ξ_a ∈ X_a, τ ∈ σ^{pp}(H^a)}.
* **Thm 6.15.1** (μ > √3 − 1, includes Coulomb): modified channel wave operators exist, Ω*Ω = 1^{pp}(H^a),
  ΩΩ* = 1_{Z_a}(P⁺), Ω H_a = H Ω, Ω D_a = P_a⁺ Ω, and L² = ⊕_a Ran Ω_a.
* [Derezinski1993]: title "Asymptotic completeness of long-range N-body quantum systems", Ann. Math. 138, 427–476;
  theorem text not read; Coulomb coverage confirmed by [DG97], [HunzikerSigal2000rmp, section] and Dereziński's
  slides. The asymptotic velocity is first in [Derezinski1991, record]. Coulomb case also [SigalSoffer1994, cited].
* [Dollard1964] [abstract]: "Convergence proofs have been found both for potential and for n-body multichannel
  scattering" (existence, not completeness).
* Classical: [DG97] Thm 5.4.1 (asymptotic velocity exists for every orbit) is for **non-singular** potentials.
  With collisions allowed: **[FejozKnaufMontgomery2021]** [section] Thm 1.12: on the free region v⁺ "is a C^{k−1}
  complete set of commuting first integrals"; **[DMMY2020]** [section]: analytic for the Newtonian n-body problem;
  [KnaufTaimanov2005] Prop. 1: analytic for n Coulomb centres. For purely repulsive Coulomb, [FuscoOliva1997,
  abstract]: asymptotic velocities are smooth first integrals in involution (Liouville integrable).
  [Herbst1974], [Hunziker1968], [Simon1971]: records only.

Corrections to our READMEs are in "Risks" below.

## D. Fock expansion

* **Comparison (done).** Liverts–Krivec 2022 [LivertsKrivec2022, most of the text], variables ξ = r12/R,
  η = (r1 + r2)/R, hyperspherical harmonics Y_{k,l}:

  | coefficient | their equations | against `../symmetry_dressing` |
  |---|---|---|
  | ψ₂₁ | (10) | equal |
  | ψ₄₂ | (12)–(13); also Liverts–Barnea 2015 eq. (19) = Z²(π−2)(5π−14)(1 − 2 sin²α sin²θ)/(180π²), attributed to Abbott–Maslen | equal |
  | ψ₆₃ | (106), (118)–(119): a₆₁ ∝ (32π − 97), a₆₃ ∝ (357π − 1112) | equal |
  | ψ₈₄ | (146), (157)–(158): b₈₀ = [π(150339π − 927292) + 1430792]/19289340000, … | equal to `out_leading_logs.txt` |
  | ψ₅₂ | (18), (35), (46) Z³ part; (88)–(90) Z² part as a Legendre series | equal numerically (5 points, 10⁻³¹, 30-digit arithmetic). Ours implies f₂ = ξ(26ξ⁴ − 65ξ² + 15 + 30 sin²α)/180 |
  | ψ₇₃, ψ₉₄, ψ₁₀,₅ | (126), appendix | not compared (not evaluated here) |

  "Equal": the difference is 0 in exact arithmetic over ℚ(π) at 12 rational points (a strong check for polynomials
  of degree ≤ 8, not a symbolic identity). `compare_liverts_krivec.py` → `out_compare_liverts_krivec.txt`
  (rerun here after the search; their formulas were transcribed from the arXiv text).
* **(i) All-orders formula.** [LivertsKrivec2022]: "For even k and maximum value of p = k/2 the RHS h_{k,k/2} of
  the FRR equals zero", so ψ_{k,k/2} is a combination of Y_{k,l}, with coefficients from the projection of the next
  equation (their (105): c₆ₗ = (1/24)∫Vψ₅₂Y₆ₗ dΩ; (151): a₈ₗ = (1/40)∫Vψ₇₃Y₈ₗ dΩ); "The presented technique makes
  it possible to calculate such AFCs for any arbitrarily large k." This is our one-step relation
  ψ_{2p,p} = R₂ψ_{2p−2,p−1}/p (24 = 2·3·4, 40 = 2·4·5; our reading, not their words). No general-k formula,
  operator power, 1/p!, other seeds or resummation there. Liverts–Barnea 2015 say of k = 2p: "a very simple task.
  Its simplest solution was detailed in Sec. 4.3 of [Abbott–Maslen]". **[AbbottMaslen1987]** [abstract]: methods
  "are used to determine the highest power logarithmic terms to sixth order"; §4.3 **not read**.
  [DemkovErmolaev1959, full]: no leading-log formula. [Myers1991], [Forrey2004], [Morgan1986]: abstracts; nothing
  found.
* **(iii) Framing.** [DemkovErmolaev1959] p. 635: the expansion "is a generalization of the well known expansion
  of the solution of ordinary differential equations in the vicinity of a regular singular point".
  [FladFladHarutyunyanSchulze2020, section]: "the asymptotic type is encoded in the meromorphic Mellin symbol of the
  parametrix … the absence of logarithmic terms requires that no multiple zeros appear in the denominator";
  two-particle edges only; the triple point: "we leave this topic for our future work"; "a complete proof of
  [Fock's] conjecture is still missing". [FHOS2009, abstract]: Ψ = Ψ₁ + |x|Ψ₂, real analytic, near a two-particle
  coalescence. [AmmannCarvalhoNistor2012, abstract]: weighted regularity. [Leray1984]: title only. Kondrat'ev,
  Melrose, Mazzeo, Vasy: not opened; they are the general theory in which "logs = multiple poles of the inverse
  indicial family" and "ρ∂ρ preserves formal solutions" are standard.
* **(iv) Which terms make the log.** [DemkovErmolaev1959] pp. 634–635: "If the potential energy of the interaction
  between the electrons is neglected … the logarithmic terms … should be absent. Actually, it is not difficult to
  show that in this special case the expression 2Va_{n−1,0} − 2Ea_{n−2,0} is orthogonal to all the spherical
  harmonics of order n, whence it follows that all the coefficients a_{np} with p > 0 vanish." [Bartlett1937]: via
  [GrabowskiChernoff2010, section], "the first to show that a simple Frobenius type expansion … fails at second
  order on account of the electron-electron interaction". The explicit pair table was not found; the general-charge
  ψ₂₁ is probably in [AbbottMaslen1987], [GottschalkAbbottMaslen1987] (not read).

## E. Maps between angular-momentum sectors

* Reduced equations per sector: [BhatiaTemkin1964, record], [PontShakeshaft1995, abstract],
  [Sadhukhan2025, abstract] (arbitrary masses, charges, L, parity). None gives or excludes an operator between
  sectors.
* Fock expansion for other symmetries: [DemkovErmolaev1959] eq. (6): Ψ = Σ_n Σ_{p ≤ [n/2]} a_{n+k,p} r^{n+k} ln^p r,
  starting from a spherical harmonic of order k = "the sum of the azimuthal quantum numbers of all the electrons".
  This is the seed structure of `../symmetry_dressing` (N particles, any symmetry). [AbbottMaslen1987] abstract:
  "The extension to states of arbitrary angular momentum and excited states is indicated." All Liverts papers found
  are S states. No S → P operator, and no statement that none exists, was found.

## Risks

Most likely "you missed" or scooping references, in order:

1. **Liverts–Krivec 2022** scoops 3b outright: ψ₆₃ and ψ₈₄ are published (also ψ₇₃, ψ₉₄, ψ₁₀,₅, which we do not
   have). `../symmetry_dressing/README.md` says they "were not compared with the literature"; now they are, and
   agree. Present them as confirmation; what is ours is the closed ψ₅₂ (their series (88) summed) and the theorem.
2. **Abbott–Maslen 1987 §4.3** (and Gottschalk–Abbott–Maslen 1987) is unread and may contain a general statement on
   the highest-power logs, for general charges. Read it before claiming 3a or the pair table 3c. Same for
   **Leray 1984** before claiming the Fuchsian/monodromy framing, and Fock 1954, Myers et al. 1991.
3. **Stuchi–López-Castillo–Almeida 2006** (and 2003) for `../symmetry_all_orders` §5. That section presents the
   Morales–Ramis argument at the Wannier point as ours, conditional and unproved; a proof of classical helium's
   non-integrability by that method is published. Cite it, read it, and either drop §5 or reduce it to a remark.
   Also cite Przybylska–Maciejewski 2025 and Combot's note on algebraic potentials.
4. Result 1: Eastwood 2005, Nikitin 1991, Miller–Post–Winternitz 2013, Kalnins–Kress–Miller. A referee will ask
   whether Nikitin's "complete set of symmetry operators of arbitrary order" covers potentials; it was not readable.
5. Result 2: Bruns/Julliard-Tosel (class of integrals), Knauf–Taimanov (asymptotic momenta), Féjoz–Knauf–Montgomery.
6. Framing of result 3: Flad–Flad-Harutyunyan–Schulze 2020, Kondrat'ev/Melrose, Demkov–Ermolaev 1959.

Statements in our READMEs that were wrong or needed a changed citation (applied to those READMEs on 2026-12-08,
except the two noted as not occurring there: "Joseph ideal" and the Fock 1958 page appear in none of them):

* `symmetry_pseudo` §7: "bounded continuous χ" → f ∈ C_∞(X) (continuous, vanishing at infinity). Cite [DG97]
  Thm 6.6.1 for existence and for 1_{{0}}(P^±) = 1^{pp}(H) (the "recalled, not verified" clause can be removed);
  first construction is Dereziński, Rev. Math. Phys. 3 (1991), not the Annals paper, whose subject is completeness.
  "Also for the classical flow": [DG97] ch. 5 excludes singular potentials; for Coulomb use Féjoz–Knauf–Montgomery.
* `symmetry_dressing` §0, §6: "Ω±A₀Ω±*" must be channel by channel: Ω_a A₀ Ω_a* lives on Ran 1_{Z_a}(P^±), and the
  channel a_max is the bound states. It is our one-line deduction from Thm 6.15.1, not a cited result.
* `symmetry_all_orders` §5: attribute the condition to Morales–Ramis (as stated in MPY Thm 1.1). One failing
  eigenvalue excludes Liouville integrability only; a single extra integral needs MPY Thm 1.2 or Ziglin, as the text
  half-says. The threshold: λ_b = 4Z/(4Z − 1) gives 9 − 8λ_b = (4Z − 9)/(4Z − 1), never an odd square for Z > 1/4,
  so "Z > 5/12" is needed only for λ_W (subagent's arithmetic on our eigenvalues; consistent with Z → 1/4 being the
  integrable limit in Tanner–Richter–Rost).
* `symmetry` (Verdict and §7): TME's sentence is about equal finite masses, not the fixed nucleus. The
  contradiction stands only through the repo's computation on their eq. (15); say so in that order.
* "Joseph ideal" must not be attributed to Eastwood 2005 (Eastwood–Somberg–Souček).
* `symmetry_dressing` §4: ψ₄₂ is now checked against the primary sources (Liverts–Barnea 2015 eq. (19),
  Liverts–Krivec 2022 eqs. (12)–(13)); the remark "the paper itself was not consulted" can go.
* Fock's English translation: sources give the first page as 138 or 145; check before citing.

Not established by this review: the theorem text of Dereziński 1993, Stuchi et al. 2006, Julliard-Tosel 2000,
Nikitin 1991, Abbott–Maslen 1987, Leray 1984 (all behind logins or unreadable scans).

## Suggested split

1. **Math-phys (CMP / Lett. Math. Phys. / J. Math. Phys. / SIGMA)**: results 1, 2, 2b together — "symmetry
   operators of the two-electron atom": differential theorem, sector intertwiners, algebraic symbols and the
   elliptic period, with scattering theory (corrected §C paragraph) as the account of what survives. Audience:
   Eastwood/Miller (symmetry operators) and Morales–Ramis/Knauf (non-integrability). The Wannier remark only as a
   citation of Stuchi et al.
2. **Atomic physics (Phys. Rev. A / J. Phys. A / Atoms)**: result 3 — leading and sub-leading logarithms of the
   Fock expansion to all orders for any seed, R₂ for unequal charges and the pair table, closed ψ₅₂, agreement with
   Liverts–Krivec through ψ₈₄, the ln(ρ/ρ₀) convention shift. Short. The monodromy/Mellin language as one section
   with the general theory cited; Proposition 2 fits either paper, better the first.
