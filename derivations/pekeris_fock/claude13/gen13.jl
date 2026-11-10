# 256-bit spectral L4+ (pure inverse of Lambda^2 - 32) of the two-centre algebraic sources, at random points.
# usage: julia --project=../../.. gen13.jl n npts seed out.txt
# columns: alpha theta  F1..F8  Lchi  chi  (see NAMES); the header lines give the Y4 projections of the sources and of chi.
include("../claude9/psi40_big.jl")
using Random
setprecision(BigFloat, 256)
const NAMES = ["sigma/xi", "sigma*s/xi", "V1*xi", "V1*xi^3", "sigma*xi", "sigma/(xi*s)", "1/s", "s"]
function main(n, npts, seed, out)
    g = SGrid(BigFloat, n)
    o = SOps(g, 32)
    H = sharmonics(g, 4)          # H[1] ∝ Y40 (C2^(1)(cos a) = 4cos^2-1), H[2] = Y41 (odd), H[3] ∝ Y42
    a, b = g.α, g.β
    s = sin.(a); σ = cos.(a ./ 2) .+ sin.(a ./ 2); ξ = sqrt(big(2)) .* sin.(b ./ 2); cb2 = cos.(b ./ 2)
    r8 = 2sqrt(big(2))
    wh = [r8 .* s .* cb2 .* σ, r8 .* s .* cb2 .* σ .* s, 4 .* sin.(b) .* σ .* ξ, 4 .* sin.(b) .* σ .* ξ .^ 3,
        g.w .* σ .* ξ, r8 .* cb2 .* σ, 2 .* sin.(b), g.w .* s]
    χ = [FockExpansion.chi(a[i, j], cos(b[i, j]) / sin(a[i, j])) for i = 1:n, j = 1:n]
    push!(wh, g.w .* χ)
    Y40 = 4 .* cos.(a) .^ 2 .- 1; Y42 = (3 .* cos.(b) .^ 2 .- s .^ 2) ./ 2
    n40, n42 = sip(g, Y40, Y40), sip(g, Y42, Y42)
    # The Sylvester solve drops the resonant pairs, which is the pure inverse only for sources orthogonal to Y4:
    # project first (in h, not in w*h).
    proj(w) = w .- g.w .* (sum(g.W ./ g.w .* w .* Y40) / n40 .* Y40 .+ sum(g.W ./ g.w .* w .* Y42) / n42 .* Y42)
    sol = [ssolve(g, o, proj(w), H) for w in wh]
    open(out, "w") do io
        for (k, w) in enumerate(wh)   # Y4 projections <Y, h>/<Y, Y> of the sources (and of chi, last)
            h = w ./ g.w
            println(io, "# P4 ", k <= 8 ? NAMES[k] : "chi", " | ", sum(g.W ./ g.w .* w .* Y40) / n40, " | ", sum(g.W ./ g.w .* w .* Y42) / n42,
                " | <Y40,Y42>=", sip(g, Y40, Y42))
        end
        Random.seed!(seed)
        for _ = 1:npts
            al, th = BigFloat(rand()) * BigFloat(π), BigFloat(rand()) * BigFloat(π)
            print(io, al, " ", th)
            for S in sol
                print(io, " ", interp(g, S, al, th))
            end
            println(io, " ", FockExpansion.chi(al, cos(th)))
        end
    end
end
main(parse(Int, ARGS[1]), parse(Int, ARGS[2]), parse(Int, ARGS[3]), ARGS[4])
