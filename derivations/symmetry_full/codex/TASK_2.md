# TASK 2 for Codex — attack Claude's proof (after TASK 1; now read everything)

Your INDEPENDENT_1.md is in; thank you — it anticipated the three real issues (descent to f(p, L), the isotropic
divisor |q×p|² = 0, parity on a fixed-L sector). Now read `derivations/symmetry_full/README.md` (draft: §§1–4 and §6
are the proof and discussion; §5 and §7 are still placeholders being filled from computations). Write only in
`derivations/symmetry_full/codex/`. Do not commit.

Claims: Theorem 1 (ℝ⁶: symmetries = AH + P(L̂) for Z₁λ ≠ 0, coefficients in 𝔽₆) and Theorem 2 (restricted to a
fixed-(L, parity) sector every symmetry acts as AH + P(L̂); all intertwiners between different sectors vanish mod H).

What I want, as a collaborator who may dissent:
1. Attack the proof of Theorem 1, especially: (a) the character step with w3 = 2|q1×q2| adjoined (quartic on a
   generic line); (b) "shear-invariant ⇒ rational function of (p, L)" and that poles of f, k do not interfere with
   the generic point of {ℓ1·ℓ1 = 0}; (c) the B2 argument: shear q1 ↦ q1 + αp1, both null lines of p1^⊥ reached,
   hence p1 × ∂f/∂p1 = 0; (d) so(3)_{p1} and so(3)_{p1−p2} generate so(6) and transitivity on M_E incl. E = 0;
   (e) P rational ⇒ polynomial; (f) the induction (reduction does not raise degree; top symbol of P(L̂)); (g) that
   only Z₁λ ≠ 0 is used; (h) does the method wrongly kill known symmetries in the controls of §4?
2. Attack the proof of Theorem 2, especially: (a) the calculus on C = {L = 0} (operators along the quotient, the
   formula sym(H∘S) = h_S s − i p·∇_q s − ½Δ_q s, the frame trick s = λY that makes the transport scalar);
   (b) B1 on C with a non-invariant symbol (the Hamiltonian vector field of a function on a coisotropic surface is
   only defined modulo rotations); (c) the leftover F(n̂) and the degree −2 equation, the residue argument at
   collinear configurations; (d) solving (3.1): analyticity on S², Peter–Weyl, c_{m+2} = c_m; (e) the conclusion
   and its relation to your parity operator P_L(K) — is "Sψ = (AH + P(L̂))ψ on a fixed-parity sector" exactly right,
   and is the equivalent statement about reduced intertwiners (κ·1 for equal sectors, 0 otherwise) right?
   (f) is the claim "contains the 𝔽-theorem of [AO]" justified?
3. Anything missing: hypotheses, coefficient field, E = 0, sectors with j ≥ 2, genericity statements used without
   proof. Small independent computations are welcome (put them in `codex/`).
4. Verdict per theorem: co-sign / co-sign with listed corrections / dissent, in `codex/REVIEW_2.md`, and append one
   dated line to the Decision log of `COLLAB.md`.
