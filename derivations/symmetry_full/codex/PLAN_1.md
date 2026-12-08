# Independent symmetry workstream plan

Spec: user TASK 1 and ../COLLAB.md. Research scripts, not a product change.
All writes stay here, except the explicitly requested append to ../COLLAB.md.
No commits; no Claude derivation or scripts are read.

- [x] Derive S, odd/even P, and even D reduced Laplacians; check all tensor
      components against Cartesian differentiation with independent test jets.
- [x] Build a right-normal-form Taylor-jet intertwiner search from scratch.
      Use arbitrary coefficient jets, finite-field ranks, and projections onto
      low jets. Check known Coulomb/free controls, orders <=1 and <=2.
      Record every truncation and avoid identifying modular ranks with Q ranks.
- [x] Solve the six-dimensional conformal-Killing compatibility equations
      symbolically for every active-coupling pattern and both free E cases.
- [x] Write INDEPENDENT_1.md with formulas, exact controls, search counts and
      limitations, and an independent assessment of the all-order problem.
- [x] Re-run verification, inspect outputs, append the dated decision-log entry.

Rulings: the supplied task already specifies scope, methods and deliverables;
execute directly. A separate worktree, product design approval, commits and
files outside this directory would contradict the user's explicit instructions.

Completed: 93 main finite-field rank runs (two primes for coupled S->sector
order-two checks), exact Cartesian/CKV/finite-type/parity identities, and exact
control families attaining every reported nonzero dimension. Main sweeps used
about 485 seconds; all deliverables are retained. No Claude proof/scripts read.
