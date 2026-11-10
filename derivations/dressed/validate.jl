# Validation of the dressed chain (dressed.jl).
# usage: julia --project=. validate.jl [n] [K]
using DoubleFloats
include("dressed.jl")
const T = Double64
n = parse(Int, get(ARGS, 1, "40"))
K = parse(Int, get(ARGS, 2, "16"))
const Eex = T(big"-2.903724377034119598311159245194404446696905")
g = SGrid(T, n)
cache = Dict{Int,Any}()
L = WLam(g)
Z = 2
σ = sigma(g)
ξ = xi(g)
function relerr(a, b, K)
    # relative to the size of order k; an order that vanishes (φ_1 for s = -ψ10) counts absolutely
    function scale(k)
        m = maximum(maximum(abs, b[(k, p)]) for p = 0:k÷2)
        m < 1e-20 ? one(m) : m
    end
    maximum(Float64(maximum(abs, a[(k, p)] - b[(k, p)]) / scale(k)) for k = 0:K for p = 0:k÷2)
end

println("== 0. the operator w·Λ² and the Kato identity ==")
for k in (2, 4, 6)
    _, hb = ops!(cache, g, k)
    e = maximum(maximum(abs, wlam(L, H) - k * (k + 4) * g.w .* H) / maximum(abs, H) for H in hb.H)
    @printf("k=%d: max |wΛ²Y - k(k+4) wY| / max|Y| = %.1e\n", k, Float64(e))
end
s1 = Z * σ - ξ / 2
wV = wpot(g, T(Z))
@printf("s = -ψ10: max |wΛ²s - (5ws + 2wV)| = %.1e   (ΔS = -2V/ρ: the Coulomb potential cancels)\n", Float64(maximum(abs, wlam(L, s1) - 5g.w .* s1 - 2wV)))
gs2 = s1 .^ 2 + (s1 .* wlam(L, s1) - wlam(L, s1 .^ 2) / 2) ./ g.w
# |∇S|² = 2Z² + 1/2 - Z r̂12·(r̂1 - r̂2), with r̂12·r̂1 = (r1 - r2 cosθ)/r12 etc.
c1 = cos.(g.α ./ 2)
c2 = sin.(g.α ./ 2)
cθ = cos.(g.β) ./ sin.(g.α)
exact = 2Z^2 + T(1) / 2 .- Z .* ((c1 .- c2 .* cθ) .+ (c2 .- c1 .* cθ)) ./ ξ
@printf("s = -ψ10: max |s² + |∇s|² - (2Z² + 1/2 - Z r̂12·(r̂1 - r̂2))| = %.1e, range of |∇S|²: [%.4f, %.4f]\n", Float64(maximum(abs, gs2 - exact)), Float64(minimum(exact)), Float64(maximum(exact)))

println("== (a) helium, free constants 0: Cauchy product vs dressed chain, n=$n, k ≤ $K ==")
ψ = sfock(g; Z, E = Eex, kmax = K)
ψd = dfock(g; Z, E = Eex, kmax = K, cache)
@printf("s = 0: dfock vs sfock           %.1e\n", relerr(ψd, ψ, K))
arms = Any[("κ = $κ", κ) for κ in (1.0, 1.344, 2.41, 3.0)]
push!(arms, ("s = -ψ10 = Zσ - ξ/2", s1))
push!(arms, ("s = 2.465σ - 1.121", 2.465 * σ .- 1.121))
r1 = [max(cos(a / 2), sin(a / 2)) for a in g.α]
r2 = [min(cos(a / 2), sin(a / 2)) for a in g.α]
push!(arms, ("s = Z r< + κ1 r> (kink)", Z * r2 + T(1.3444) * r1))
for (name, s) in arms
    φc = cauchy(ψ, s, K)
    free = harmonic_constants(g, φc, K; cache)
    φ = dfock(g; Z, E = Eex, kmax = K, s, free, cache)
    @printf("%-26s max rel. diff (chain - product) = %.1e;  max|φ_10| = %.1e, max|φ_21 - ψ_21| = %.1e\n", name, relerr(φ, φc, K), Float64(maximum(abs, φ[(1, 0)])), Float64(maximum(abs, φ[(2, 1)] - ψ[(2, 1)])))
end

println("== (b) toy model: no e-e repulsion, E = -Z², Ψ = exp(-Zρσ) ==")
fact(k) = prod(T.(1:k); init = one(T))
toy(κ) = Dict((k, p) => p == 0 ? (κ .- Z * σ) .^ k / fact(k) : zeros(T, n, n) for k = 0:K for p = 0:k÷2)
for κ in (0.0, 2.0, 2sqrt(T(2)))
    ex = toy(κ)
    free = harmonic_constants(g, ex, K; cache)
    φ = dfock(g; Z, E = -Z^2, kmax = K, s = κ, free, vee = false, cache)
    @printf("κ = %.3f: max rel. diff (chain - exact) = %.1e\n", Float64(κ), relerr(φ, ex, K))
end
φ = dfock(g; Z, E = -Z^2, kmax = K, s = Z * σ, vee = false, cache)
@printf("s = Zσ, all free constants 0: max_k≥1 |φ_kp| = %.1e (exact: Φ = 1)\n", Float64(maximum(maximum(abs, v) for (kp, v) in φ if kp[1] >= 1)))

println("== smoothness: tail of the 2D Chebyshev coefficients (last 8 of $n modes / largest) ==")
function chebtail(F)
    C = [cos(T(π) * m * (j + T(1) / 2) / n) for m = 0:n-1, j = 0:n-1]
    A = abs.(C * F * C')
    Float64(maximum(A[i, j] for i = 1:n, j = 1:n if max(i, j) > n - 8) / maximum(A))
end
φ1 = cauchy(ψ, s1, K)
for kp in ((1, 0), (2, 0), (2, 1), (3, 0), (4, 0), (6, 0), (8, 0), (12, 0), (16, 0))
    kp[1] <= K || continue
    m1 = maximum(abs, φ1[kp])
    @printf("(k,p)=%s: plain %.1e   s=-ψ10 %s   (max|ψ| = %.2e, max|φ| = %.2e)\n", kp, chebtail(ψ[kp]), m1 < 1e-25 ? "(φ = 0)" : @sprintf("%.1e", chebtail(φ1[kp])), Float64(maximum(abs, ψ[kp])), Float64(m1))
end
