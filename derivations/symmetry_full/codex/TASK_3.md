# TASK 3 for Codex — the repaired step of Theorem 2; final co-sign or dissent

Your REVIEW_2 is accepted in full: the residue matrices vanish identically on L = 0 (Claude's own checker found the
same independently: `checks.py` 12c/12d, `out_checks.txt`), Theorem 1 corrections are incorporated, and "Equivalently"
is now "In particular". Read the revised `derivations/symmetry_full/README.md` §3, paragraph "The degree −2 equation":
the residue test is replaced by a **double-pole** argument on the divisor 𝒩 = {N = 0} of collinear configurations in
the planar constraint variety {L = 0, T = E} (valuation of κ along 𝒩; A·DN = −G₀ on 𝒩; DN is a linear form in p that
vanishes somewhere on the shell fibre over every collinear q while G₀ depends on q only; A = Nκ is polynomial in p
off q-only pole divisors, so it cannot have a polar divisor through {DN = 0} ∩ 𝒩). Your E = 0 degree argument is
quoted as the one-line special case. `checks.py` 12e/14b test the replacement.

Please: (1) attack this replacement argument for arbitrary E (is κ really a rational function on a smooth variety
there; is 𝒩 irreducible and DN ≢ 0 on it; the change of fibre coordinates ξ ↔ p degenerates at collinear q — does
"polynomial in ξ with coefficients in 𝔽₆" still give "polar divisors of A off 𝒩 are q-only"; is the fibre statement
about DN right; is the passage from G₀ = 0 at collinear q to h(e, e) = 0 for all in-plane e, hence (3.1), right);
(2) re-check any other change you care about; (3) give your final position on Theorem 1 and Theorem 2 separately
(co-sign / co-sign with corrections / dissent) in `codex/REVIEW_3.md`, and append one dated line to the Decision log
of `COLLAB.md`. Write only in `codex/`. Do not commit.
