# Extra 256-bit spectral columns: L4+[s*v] (for the Z^3 term 12 psi41^(3)) and L4+[psi41^(2)] (part of the pure-Z core; class test).
# usage: julia --project=../../.. gen13b.jl n npts seed out.txt      columns: alpha theta L4+[s v] L4+[psi41_z2]
include("../claude9/psi40_big.jl")
using Random
setprecision(BigFloat, 256)
function main(n, npts, seed, out)
    g = SGrid(BigFloat, n)
    o = SOps(g, 32)
    H = sharmonics(g, 4)
    a, b = g.α, g.β
    s = sin.(a)
    wh = [g.w .* s .* cos.(b), g.w .* [FockExpansion.psi41_z2(a[i, j], acos(cos(b[i, j]) / sin(a[i, j]))) for i = 1:n, j = 1:n]]
    Y40 = 4 .* cos.(a) .^ 2 .- 1; Y42 = (3 .* cos.(b) .^ 2 .- s .^ 2) ./ 2
    n40, n42 = sip(g, Y40, Y40), sip(g, Y42, Y42)
    proj(w) = w .- g.w .* (sum(g.W ./ g.w .* w .* Y40) / n40 .* Y40 .+ sum(g.W ./ g.w .* w .* Y42) / n42 .* Y42)
    sol = [ssolve(g, o, proj(w), H) for w in wh]
    open(out, "w") do io
        for w in wh
            println(io, "# P4 | ", sum(g.W ./ g.w .* w .* Y40) / n40, " | ", sum(g.W ./ g.w .* w .* Y42) / n42)
        end
        Random.seed!(seed)
        for _ = 1:npts
            al, th = BigFloat(rand()) * BigFloat(π), BigFloat(rand()) * BigFloat(π)
            println(io, al, " ", th, " ", interp(g, sol[1], al, th), " ", interp(g, sol[2], al, th))
        end
    end
end
main(parse(Int, ARGS[1]), parse(Int, ARGS[2]), parse(Int, ARGS[3]), ARGS[4])
