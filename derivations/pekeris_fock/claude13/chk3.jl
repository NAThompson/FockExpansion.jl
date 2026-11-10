include("../claude9/psi40_big.jl")
setprecision(BigFloat, 256)
println(FockExpansion.PSI41_Z2_PURE, " prec ", precision(FockExpansion.PSI41_Z2_PURE[1]))
for n in (48, 64)
    g = SGrid(BigFloat, n)
    a, b = g.α, g.β
    f = [FockExpansion.psi41_z2(a[i, j], acos(cos(b[i, j]) / sin(a[i, j]))) for i = 1:n, j = 1:n]
    Y40 = 4 .* cos.(a) .^ 2 .- 1; Y42 = (3 .* cos.(b) .^ 2 .- sin.(a) .^ 2) ./ 2
    println(n, " ", Float64(sip(g, f, Y40) / sip(g, Y40, Y40)), " ", Float64(sip(g, f, Y42) / sip(g, Y42, Y42)))
end
