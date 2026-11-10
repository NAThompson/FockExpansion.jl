# 256-bit spectral L4+ of V_c D^(j) (A1..A4) and of V_c D_alg^(j), at random points and at the first rows of claude9/spec40.txt.
# usage: julia --project=../../.. gen16.jl n npts seed nspec out.txt
# columns: alpha theta | A1 A2 A3 A4 (V0D1, V1D1, V0D2, V1D2) | same four for D_alg
include("../claude9/psi40_big.jl")
include("dalg.jl")
using Random
setprecision(BigFloat, 256)
function main(n, npts, seed, nspec, out)
    g = SGrid(BigFloat, n)
    o = SOps(g, 32)
    H = sharmonics(g, 4)
    a, b = g.α, g.β
    s = sin.(a); σ = cos.(a ./ 2) .+ sin.(a ./ 2); cb2 = cos.(b ./ 2)
    w0 = 2sqrt(big(2)) .* s .* cb2          # g.w / xi
    w1 = 4 .* sin.(b) .* σ                  # g.w * V1
    cl = [zcoef((FockExpansion.classical(a[i, j], b[i, j], BigFloat(Z)) for Z = 0:3)...) for i = 1:n, j = 1:n]
    al = [zcoef((D_alg(a[i, j], b[i, j], BigFloat(Z)) for Z = 0:3)...) for i = 1:n, j = 1:n]
    wh = Matrix{BigFloat}[]
    for D in (cl, al), j = 1:2, w in (w0, w1)
        push!(wh, w .* getindex.(D, j))
    end
    Y40 = 4 .* cos.(a) .^ 2 .- 1; Y42 = (3 .* cos.(b) .^ 2 .- s .^ 2) ./ 2
    n40, n42 = sip(g, Y40, Y40), sip(g, Y42, Y42)
    proj(w) = w .- g.w .* (sum(g.W ./ g.w .* w .* Y40) / n40 .* Y40 .+ sum(g.W ./ g.w .* w .* Y42) / n42 .* Y42)
    sol = [ssolve(g, o, proj(w), H) for w in wh]
    open(out, "w") do io
        for w in wh
            println(io, "# P4 | ", sum(g.W ./ g.w .* w .* Y40) / n40, " | ", sum(g.W ./ g.w .* w .* Y42) / n42)
        end
        Random.seed!(seed)
        pts = [(BigFloat(rand()) * BigFloat(π), BigFloat(rand()) * BigFloat(π)) for _ = 1:npts]
        for (k, l) in enumerate(eachline(joinpath(@__DIR__, "../claude9/spec40.txt")))
            k > nspec && break
            r = split(l); push!(pts, (parse(BigFloat, r[1]), parse(BigFloat, r[2])))
        end
        for (al_, th) in pts
            println(io, al_, " ", th, " ", join([string(interp(g, S, al_, th)) for S in sol], " "))
        end
    end
end
main(parse(Int, ARGS[1]), parse(Int, ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4]), ARGS[5])
