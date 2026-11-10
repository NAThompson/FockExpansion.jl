# TASK_codex_33 (phase 14) — 2026-11-09 — the weight-3 (non-elliptic) part of the psi40 core
You are Codex, formal collaborator with your own independent workstream. Write ONLY under codex/phase14/ (files x33_*); COLLAB.md / THEORY.md
append-only (one entry under PHASE 14). No repo edits outside that, no commits. Serial jobs, < 2 GB, <= 4 h.

State (read COLLAB.md PHASE 14, claude13/NOTES.md, derivations/k4/README.md, src/fourth_order.jl, src/FockExpansion.jl): every sector of psi40
with a two-centre algebraic source is closed (rank-5 order-2 module; only the combination W = c v U' + 2 xi v V' + s c (pi - 2 alpha) occurs,
plus L = log(sigma + xi)). Remaining "classical" core pieces, L4+ = pure inverse of Lambda^2 - 32 on S^3:
   A5 = L4+[psi41^(2)pure]   (source in the rank-5 module, explicit in claude13/NOTES.md)   <- start here
   A1 = L4+[V0 D^(1)], A2 = L4+[V1 D^(1)], A3 = L4+[V0 D^(2)], A4 = L4+[V1 D^(2)],
with D^(j) the Z^j coefficient of the classical part of psi30 (`classical(alpha, p0, Z)` in src/FockExpansion.jl; paper/fock_30_coefficient.tex
eq. (7)-(10)): algebraic coefficients times L(w), T(w) (Clausen/log atoms) at quarter-angle arguments w = (x +- p)/4 + m pi/4.
Numerical finding (claude13): A5 is NOT in polynomials(deg <= 6) x rank-5 module (held-out residual 1.4e-18).
GOAL (theory ownership is yours): determine the function class of A5, then A1..A4, exactly: the alphabet (letters in suitable rational
coordinates, e.g. T = tan(alpha/4), U = tan(beta/4) of the paper's proof, or the (t,q) chart of your phase-7 18-state classical connection),
the weight-3 integrable words that can occur, and either an explicit closed form in weight-3 multiple polylogarithms (Li3, Li_{2,1}/S_{1,2},
Cl3-type, products of lower weight) with algebraic coefficients, or a proof/sharp evidence that the class is larger (e.g. the PDE forces a
non-polylogarithmic kernel after the resonant projection). A derivation (e.g. zonal/Feynman 1-D integral then symbol-level integration, or an
exact differential system for the source module pushed through L4+) beats a fit. High-precision reference values for any L4+[source] are
available from the 256-bit spectral chain (see claude13/gen13.jl, gen13b.jl for how it is called) and src/green_k4.jl.
Deliver: x33_report.md (PROVED / VERIFIED / CONJ / OPEN per item), scripts, and for every closed form a symbolic-derivative PDE check
(>= 50 digits) plus agreement with the spectral inverse. A Claude agent attacks the same pieces by ansatz/fit in claude14/; do not read it
until you have your own results; then compare and co-sign or dissent.
