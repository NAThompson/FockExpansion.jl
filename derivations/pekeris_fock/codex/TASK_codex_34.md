# TASK_codex_34 (phase 14) — 2026-11-09 — explicit representation of A1..A4 (V x Clausen part of psi30)
You are Codex, formal collaborator, independent workstream. Write ONLY under codex/phase14/ (files x34_*); COLLAB.md / THEORY.md append-only
(one entry under PHASE 14). No other repo edits, no commits. Serial jobs, < 2 GB, <= 4 h.
State: read COLLAB.md PHASE 14, your x33_report.md, claude14/NOTES.md (word forms in separating coordinates phi, eta; zonal generating
functions; Li2 trigger), claude15/NOTES.md (panel core; (Lambda^2+3) N0 = elementary source), claude13/NOTES.md.
The ONLY part of psi40 without an explicit formula: A1 = L4+[V0 D^(1)], A2 = L4+[V1 D^(1)], A3 = L4+[V0 D^(2)], A4 = L4+[V1 D^(2)],
D^(j) = Z^j coefficient of the classical part of psi30 (`FockExpansion.classical`). You already have exact rational 18-atom rows for these sources.
GOAL: an explicit, verified integral representation of lowest possible dimension (target: one-dimensional with an integrand of rational
functions, logs, Li2/Cl2; two-dimensional elementary is acceptable) for each A_i — or for natural recombinations if the classical/panel split
of psi30 is the wrong cut (e.g. L4+[V_c psi30^(j)] as a whole via psi30 = L3^-1 h30 and chi = L2+ h_chi, minus the claude15 panel pieces).
Derive it (zonal/Feynman representation of D or of its source h30; Fourier-separation in the claude14 coordinates; resolvent identities;
your 18-atom differential system pushed through the Green kernel) and verify against the spectral L4+ (see claude13/gen13*.jl, claude14) to
>= 25 digits at >= 4 generic points with no fitted constants (Y4 purity included). Also extract in closed form the constant-sectors that
claude14 found solvable at weight 3 ([log 2], [G/pi], [pi] sectors of A1..A4) if cheap. Mark PROVED / VERIFIED / CONJ / OPEN.
A Claude agent attacks the same goal in claude16/; do not read it until you have your own result; then compare and co-sign or dissent.
