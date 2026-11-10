# Finer pieces of the psi41 harmonic constants from the spectral chain (E = a21 = 0).
#  tag a1a2a3a4 : P_l[V_a4 psi30^{a1a2a3}] and its psi42 piece, with V^(j) = V0 (a=0) or -V1 (a=1) at level j
#  N a b f      : P_l[V_a L3^{-1}(V_b f)],  f in {one, sx (=sigma*xi), v, sin (=sin alpha), chi}   (plain V0, V1, no signs)
#  M a f        : P_l[V_a L3^{-1} f],       f in {xi, xi3, sv (=sigma*v)}
# usage: julia spectral_pieces.jl n bits
include(joinpath(@__DIR__, "..", "..", "k4", "fock_spectral_cheb.jl"))
n = parse(Int, ARGS[1]); bits = parse(Int, ARGS[2])
setprecision(BigFloat, bits)
T = BigFloat
g = SGrid(T, n)
t0 = time()
ops = Dict(k => SOps(g, k * (k + 4)) for k = 1:3)
println("ops done ", time() - t0); flush(stdout)
hbs = Dict(k => HBasis(g, k) for k = 1:4)
wv = (2sqrt(T(2)) * sin.(g.α) .* cos.(g.β ./ 2), 4 * sin.(g.β) .* (cos.(g.α ./ 2) + sin.(g.α ./ 2)))
function chain(wVs)   # wVs[k] = w*V used at level k
    ψ = Dict{Tuple{Int,Int},Matrix{T}}((0, 0) => ones(T, n, n))
    get0(k, p) = get(ψ, (k, p), zeros(T, n, n))
    for k = 1:3
        o = ops[k]; hb = hbs[k]
        for p = (k÷2):-1:0
            wh(ψk1) = g.w .* (2(k + 2) * (p + 1) * ψk1 + (p + 1) * (p + 2) * get0(k, p + 2)) - 2wVs[k] .* get0(k - 1, p)
            if iseven(k) && p < k ÷ 2 && haskey(ψ, (k, p + 1))
                cc = -hcoef(hb, wh(get0(k, p + 1)), 1 ./ g.w) ./ (2(k + 2) * (p + 1))
                ψ[(k, p+1)] += hcombo(hb, cc)
            end
            ψ[(k, p)] = ssolve(g, o, wh(get0(k, p + 1)), hb)
        end
    end
    ψ
end
P4(wf) = hcoef(hbs[4], wf, 1 ./ g.w)[[1, 3]]
L3(wh) = ssolve(g, ops[3], wh, hbs[3])
sgnV(a) = a == 0 ? wv[1] : -wv[2]
pr(name, c) = (println(name, " l=0 ", c[1]); println(name, " l=2 ", c[2]); flush(stdout))
ψ20 = Dict()
for a1 = 0:1, a2 = 0:1, a3 = 0:1
    ψ = chain((sgnV(a1), sgnV(a2), sgnV(a3)))
    ψ20[(a1, a2)] = ψ[(2, 0)]
    for a4 = 0:1
        pr("tag $a1$a2$a3$a4", P4(sgnV(a4) .* ψ[(3, 0)]))
        pr("tag42 $a1$a2$a3$a4", P4(2sgnV(a4) .* ψ[(3, 1)]) / 24)
    end
end
println("tags done ", time() - t0)
σ = cos.(g.α ./ 2) + sin.(g.α ./ 2); ξ = sqrt(T(2)) * sin.(g.β ./ 2); v = cos.(g.β)
χ = ψ20[(0, 1)] + ψ20[(1, 0)] + σ .* ξ / 3 + (T(π) + 4) / (9T(π)) * v
println("chi(0.7,1.1) = ", interp(g, χ, T(7) / 10, T(11) / 10))
println("psi20^(00) - 1/12: ", maximum(abs.(ψ20[(0, 0)] .- T(1) / 12)), "  psi20^(11) - (1/3+sin/2): ", maximum(abs.(ψ20[(1, 1)] - (T(1) / 3 .+ sin.(g.α) / 2))))
fs = Dict("one" => ones(T, n, n), "sx" => σ .* ξ, "v" => v, "sin" => sin.(g.α), "chi" => χ)
for (nm, f) in fs, b = 0:1
    S = L3(wv[b+1] .* f)
    for a = 0:1
        pr("N $a $b $nm", P4(wv[a+1] .* S))
    end
end
for (nm, f) in ("xi" => ξ, "xi3" => ξ .^ 3, "sv" => σ .* v)
    S = L3(g.w .* f)
    for a = 0:1
        pr("M $a $nm", P4(wv[a+1] .* S))
    end
end
println("done ", time() - t0)
