# TASK_codex_32 (phase 14) — 2026-11-09 — closed forms of the psi41 harmonic constants
You are Codex, formal collaborator with your own independent workstream. Write ONLY under codex/phase14/ (files x32_*);
COLLAB.md / THEORY.md append-only (one entry under PHASE 14). No repo edits outside that, no commits. Serial jobs, < 2 GB, <= 3 h.

Background (repo root /Users/nathompson7/FockExpansion.jl; see derivations/k4/README.md, src/fourth_order.jl, src/FockExpansion.jl,
paper/fock_30_coefficient.tex): k = 4 is resonant, so <Y_{4l}, h40> = 0 with h40 = 12 psi41 + 2 psi42 - 2 V psi30 + 2 E psi20 fixes the
Y40 = 4cos^2(alpha)-1 and Y42 = sin^2(alpha) P2(cos theta) components of psi41:
   psi41 = Z psi^(1) + Z^2 psi^(2) + Z^3 psi^(3) + c0 Y40 + c2 Y42,
   c_l = c_{l,1} Z + c_{l,2} Z^2 + c_{l,3} Z^3 + Z[(3pi-8)E/(540 pi) - (5pi-14) a21/(90 pi)] * (1 or 4).
The six pure-Z numbers c_{l,j} are known only numerically (40 digits, PSI41_HARMONIC in src/fourth_order.jl; they are the TOTAL Y4
projections of psi41, i.e. psi^(1), psi^(3) and the pure psi^(2) carry none). They are <Y_l, V psi30>-type integrals over S^3
(measure sin^2(alpha) sin(theta) d alpha d theta) of V times the Z-sectors of psi30 (Clausen part D + elliptic panels, paper eq. 2).

GOAL: exact closed forms for all six c_{l,j} (expected: rational combinations of a short list of constants such as pi, log 2, Catalan G,
zeta(3), possibly sqrt2 / log(1+sqrt2) / Im Li3((1+i)/2), divided by powers of pi) — DERIVED, not only guessed, as far as you can.
Suggested exact route (yours to change): self-adjointness. With L_k = Lambda^2 - k(k+4):
   <V Y, psi30> = <g, h30>, (L_3) g = V Y   (g is elementary: zonal ODEs about e2 and about +-e1 with half-integer frequency),
   h30 = 10 psi31 - 2 V psi20 + 2 E psi10, and psi20 = poly + Z chi + ..., (L_2) chi = h_chi algebraic (two-centre),
so that everything reduces to S^3 integrals of algebraic functions times at most one dilogarithmic function (chi, or L_2^+ (V g)).
Deliver: (1) the constants to >= 60 digits by a method independent of the repo's spectral chain; (2) closed forms with a derivation or,
failing that, PSLQ identifications obeying the chance-level cap n*log10(H) <= digits-10 with a positive control; (3) a check script.
State PROVED / VERIFIED / CONJ / OPEN per item. A Claude agent attacks the same constants numerically in claude12/ (do not read it
until you have your own numbers; then compare and co-sign or dissent).
