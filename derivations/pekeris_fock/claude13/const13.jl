# Harmonic constants of the closed forms by spectral quadrature on the (X, Y) rectangle (Fejer rule, weight of S^3):
#   a_k = -<Y40, F_k^raw>/<Y40, Y40>,  b_k = -<Y42, F_k^raw>/<Y42, Y42>.   usage: julia const13.jl n bits out
include("closed13.jl")
include("../claude9/fock_spectral_copy.jl")
function main(n, bits, out)
    setprecision(BigFloat, bits)
    g = SGrid(BigFloat, n)
    a, b = g.α, g.β
    P = [parts13(a[i, j], acos(cos(b[i, j]) / sin(a[i, j]))) for i = 1:n, j = 1:n]
    Y40 = [p.Y40 for p in P]; Y42 = [p.Y42 for p in P]
    n40, n42 = sip(g, Y40, Y40), sip(g, Y42, Y42)
    open(out, "w") do io
        for k = 1:6
            f = [F13_raw(k, p) for p in P]
            println(io, k, " ", -sip(g, f, Y40) / n40, " ", -sip(g, f, Y42) / n42)
        end
        # pure psi41^(2) constants, same quadrature applied to the repo closed form without its stored constants
        f = [FE.psi41_z2(a[i, j], acos(cos(b[i, j]) / sin(a[i, j]))) - FE.PSI41_Z2_PURE[1] * P[i, j].Y40 - FE.PSI41_Z2_PURE[2] * P[i, j].Y42 for i = 1:n, j = 1:n]
        println(io, "41 ", -sip(g, f, Y40) / n40, " ", -sip(g, f, Y42) / n42)
    end
end
main(parse(Int, ARGS[1]), parse(Int, ARGS[2]), ARGS[3])
