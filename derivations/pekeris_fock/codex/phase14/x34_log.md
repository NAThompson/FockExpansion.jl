# TASK 34 execution log

- Read TASK_codex_34.md, COLLAB PHASE 14, x33_report.md, and Claude13/14/15
  NOTES plus the relevant implementations. Kept Claude16 unread until the
  independent freeze. Existing working-tree changes were left untouched.
- Derived the regularized-word constant sources directly from the classical
  formula. The initial basis missed v/s; enlarging it and deriving
  I[v/s]=-sv/16 gave twelve exact source reductions.
- Derived five common L/W moments and all twelve F harmonic constants.
  A scratch log-cos integration initially used tan(2r) where tan(r) was needed;
  the exact F1 normalization check caught this. After fixing the exponent,
  a general symbolic rational primitive introduced unnecessary branch-dependent
  atan(pi) expressions. Replacing it by exact residues at 0,-1 and continuous
  endpoint logs gave the clean exact identities in x34_moments.json.
- A bivariate symbolic verification of the one-centre s and 1/s formulas
  stalled in polynomial gcd computation and was interrupted. The successful
  final verifier uses a small univariate sine/cosine chart, proving both PDE
  and purity exactly. The successful six F PDE checks were retained and rerun.
- Generated independent 256-bit n=64 and n=80 references for the twelve source
  polynomials. Completed checks give 48 comparisons at four generic points,
  max discrepancy 3.75688233933e-64 and max purity moment 1.36764852894e-76.
- Froze the source rows, exact proofs, evaluator and numerical results in
  x34_independent.md before reading/listing Claude16. The full Ai integral
  requirement was explicitly OPEN at the freeze.
- Compared all twelve source rows with the available Claude16 algebraic
  calculation by executing only its read-only symbolic prefix. Exact agreement.
  No completed integral / NOTES artifact existed at first comparison.
- Authored x34_report.md with a requirement-by-requirement status ledger.
  Full Ai integrals remain OPEN; no minimality / non-MPL theorem is claimed.

## Resources and scheduling qualification

Completed scientific Julia jobs were single-threaded and serial; measured
peaks were 595,918,848 and 615,940,096 bytes. The successful exact PDE checker
peaked at 117,653,504 bytes, and the completed numerical checker at 34,324,480
bytes. The interrupted preliminary symbolic gcd calculation did not record
its own peak; the memory figures are measurements of completed runs, not a
certificate for that aborted run. No observed measurement exceeded 2 GB.

Two short exploratory Python probes were launched without first retrieving
the preceding probe's completion; a brief overlap cannot be excluded. This
is a qualification to the requested strict serial-job discipline. All final
certificate generation, reference solves, verifiers, and comparison were
executed serially. No agents were spawned.

The first Python invocation failed because the default environment had no
SymPy. Existing cached SymPy/mpmath were used via PYTHONPATH thereafter,
with -B throughout; no packages were installed. No commit was made.

Final verification also checks the formulas printed in the report against the
exact JSON rows. Early versions of that documentation checker did not parse
implicit products, notably Python's special interpretation of `2J`; the final
report uses explicit multiplication in that table. The numerical formulas
were unchanged. The final wrapper passes all five serial check programs,
12 report-table identities, and nine unchanged independence-freeze hashes.
