# sanity: known combinations of the spectral columns
using FockExpansion, Printf
setprecision(BigFloat, 256)
rows = [parse.(BigFloat, split(l)) for l in eachline("d80.txt") if !startswith(l, "#")]
B = (big(π) - 2) / (3big(π))
E = BigFloat[]; M = zeros(BigFloat, 0, 2)
for r in rows[1:8]
    a, t = r[1], r[2]; F = r[3:end]
    s = sin(a)
    e1 = 2F[7] + 5F[8] + (s + 8 * (4cos(a)^2 - 1) / (15big(π))) / 4
    e2 = B * (5F[4] / 6 - F[3] + F[5] - F[1]) - FockExpansion.psi41_z2(a, t)
    push!(E, e2); global M = vcat(M, [FockExpansion.harmonic40(a, t) FockExpansion.harmonic42(a, t)])
    @printf("%.2e %.2e\n", e1, e2)
end
c = M[1:2, :] \ E[1:2]
println(Float64.(c), " resid ", Float64.(E[3:end] - M[3:end, :] * c))
