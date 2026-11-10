# The assembled E- and a21-dependent parts of psi40 against the 256-bit spectral Fock chain (claude9/psi40_big.jl).
#   psi40 = C(Z) + E*A1(Z) + E^2/96 + a21*D(Z, E)      (all pure: no Y4 component)
# usage: julia --project=../../.. chk_chain.jl n
include("../claude9/psi40_big.jl")
include("psi40_sectors.jl")
using Printf
setprecision(BigFloat, 256)
n = parse(Int, ARGS[1])
g = SGrid(BigFloat, n)
pts = [(big"0.7", big"1.1"), (big"1.5", big"0.3"), (big"2.3", big"2.0"), (big"0.2", big"2.9"), (big"1.2", big"1.6")]
a21 = big"0.4"
for Z in (1, 2, 3)
    run(E, a) = sfock(g; Z, E, kmax = 4, free = Dict((2, 1) => a))[(4, 0)]
    p0, pp, pm, pa = run(0, 0), run(1, 0), run(-1, 0), run(1, a21)
    eA = eE2 = eD = big(0.0)
    for (a, t) in pts
        v0, vp, vm, va = (interp(g, p, a, t) for p in (p0, pp, pm, pa))
        eA = max(eA, abs((vp - vm) / 2 - dE_psi40(a, t; Z = big(Z), E = big(0), a21 = big(0))))
        eE2 = max(eE2, abs((vp + vm) / 2 - v0 - big(1) / 96))
        eD = max(eD, abs((va - vp) / a21 - da21_psi40(a, t; Z = big(Z), E = big(1))))
    end
    @printf("n=%d Z=%d  max|A1 - chain| = %.2e   max|E^2 coefficient - 1/96| = %.2e   max|d/da21 - chain| = %.2e\n", n, Z, eA, eE2, eD)
end
