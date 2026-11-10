# Least-squares fit of the spectral L4+ data (gen13.jl) in the order-2 rank-5 module with polynomial coefficients (R = 1 slice).
# usage: julia fit13.jl d80.txt deg [d64.txt]      -> coef_<k>.txt for each column k
using LinearAlgebra, Printf
using ClausenFunctions: cl2
setprecision(BigFloat, 256)
const NAMES = ["sigma/xi", "sigma*s/xi", "V1*xi", "V1*xi^3", "sigma*xi", "sigma/(xi*s)", "1/s", "s", "chi(L4+)", "chi"]
const ATOMS = ["1", "alpha", "L", "U", "V"]
function atoms(r1, r2, r12)
    R2 = r1^2 + r2^2
    P = sqrt(2R2 - r12^2)
    d, s = r1 - r2, r1 + r2
    L5 = r12 * P + s * d
    α = 2atan(r2 / r1)
    β = asin((R2 - r12^2) / R2)
    pp = BigFloat(π)
    DL = cl2(α - β) + cl2(pp + β - α) - cl2(pp - α - β) - cl2(α + β)
    lg = β * log((2r1 * r2)^2 / L5^2) + (β + α) * log((s^2 - r12^2) / (2r1 * r2)) + (β - α) * log((r12^2 - d^2) / (2r1 * r2))
    Ω = lg - DL
    [one(r1), α, log((s + r12) / sqrt(R2)), Ω + pp * log((d + r12)^2 / L5), P * (β + pp / 2)]
end
function monos(n)
    v = NTuple{3,Int}[]
    for j = 0:1, i = 0:n, k = 0:n
        i + j + k <= n && push!(v, (i, j, k))
    end
    v
end
xi(a, t) = sqrt(2sin(BigFloat(π) / 4 - a / 2)^2 + 2sin(a) * sin(t / 2)^2)
function load(file)
    rows = [parse.(BigFloat, split(l)) for l in eachline(file) if !startswith(l, "#")]
    permutedims(hcat(rows...))
end
function main()
    D = load(ARGS[1]); n = parse(Int, ARGS[2])
    if length(ARGS) >= 3
        D2 = load(ARGS[3]); m = size(D2, 1)
        for k = 3:size(D, 2)
            @printf("col %-14s  max|n80-n64| = %.2e\n", NAMES[k-2], Float64(maximum(abs.(D[1:m, k] - D2[:, k]))))
        end
    end
    ms = monos(n)
    geo = [(cos(D[i, 1] / 2), sin(D[i, 1] / 2), xi(D[i, 1], D[i, 2])) for i = 1:size(D, 1)]
    M = permutedims(hcat([vcat([a .* [g[1]^i * g[2]^j * g[3]^k for (i, j, k) in ms] for a in atoms(g...)]...) for g in geo]...))
    ntr = size(D, 1) - 200
    sc = [norm(M[1:ntr, j]) for j = 1:size(M, 2)]
    Ms = M ./ sc'
    F = qr(Ms[1:ntr, :])
    s = [sin(D[i, 1]) for i = 1:size(D, 1)]; x = [g[3] for g in geo]
    mults = Dict("1" => one.(s), "s" => s, "xi" => x, "s*xi" => s .* x)
    for k = 3:size(D, 2), (mn, mv) in mults
        y = D[:, k] .* mv
        c = F \ y[1:ntr]
        rtr = norm(Ms[1:ntr, :] * c - y[1:ntr]) / norm(y[1:ntr])
        rte = norm(Ms[ntr+1:end, :] * c - y[ntr+1:end]) / norm(y[ntr+1:end])
        @printf("col %-14s mult %-5s deg %d unknowns %d  train %.2e  test %.2e\n", NAMES[k-2], mn, n, size(M, 2), Float64(rtr), Float64(rte))
        if rte < 1e-30
            c ./= sc
            open("coef_$(k-2)_$(replace(mn, "*" => "")).txt", "w") do io
                idx = 0
                for a in ATOMS, (i, j, kk) in ms
                    idx += 1
                    println(io, "$a r1^$i r2^$j r12^$kk | ", c[idx])
                end
            end
        end
    end
end
main()
