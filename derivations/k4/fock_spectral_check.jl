# Checks and measurements for fock_spectral.jl against the earlier fock_spectral_cheb.jl.
# usage: julia --project=ENV fock_spectral_check.jl section...
#   accept     old vs new in BigFloat(256), k ≤ 12 (no packages needed)
#   closed     package closed forms ψ₁₀ … ψ₄₀ (ENV needs FockExpansion: the repository project)
#   cond       conditioning of the old eigenvector matrices and operator norms
#   resonance  resonant pairs to k = 120
#   interp     evaluation near the coalescences
#   accuracy   truncation and roundoff vs n, and the run to k = 60 at n = 128
#   timing     old vs new                 (accuracy, timing need DoubleFloats: ../hero project)
using LinearAlgebra, Printf, Random
module Old
include("fock_spectral_cheb.jl")
end
module New
include("fock_spectral.jl")
end
const sections = isempty(ARGS) ? ["accept", "cond", "resonance", "interp"] : ARGS
if any(in(sections), ("accuracy", "timing"))
    using DoubleFloats
end
if "closed" in sections
    using FockExpansion
end
BLAS.set_num_threads(1)
setprecision(BigFloat, 256)
const Eex = big"-2.903724377034119598311159245194404446696905"
Random.seed!(1)
const pts = [(0.2 + 2.7 * rand(), 0.2 + 2.7 * rand()) for _ = 1:20]

# Run the chain to order K and keep the values at `pts` (as BigFloat), max|ψ_k| and the
# time of each order. A chain that stops with an error keeps the orders it reached.
function run(
    M,
    ::Type{T},
    n,
    K;
    Z = 2,
    E = Eex,
    free = Dict{Tuple{Int,Int},Any}(),
) where {T}
    tg = @elapsed g = M.SGrid(T, n)
    vals = Dict{Tuple{Int,Int},Vector{BigFloat}}()
    scale = Dict{Int,Float64}()
    times = Float64[]
    try
        M.sfock(
            g;
            Z,
            E,
            kmax = K,
            free,
            keep = 2,
            onk = function (k, ψ, t)
                push!(times, t)
                scale[k] = maximum(Float64(maximum(abs, ψ[(k, p)])) for p = 0:(k÷2))
                for p = 0:(k÷2)
                    vals[(k, p)] =
                        [BigFloat(M.interp(g, ψ[(k, p)], T(a), T(t))) for (a, t) in pts]
                end
            end,
        )
    catch err
        err isa ErrorException || rethrow()
    end
    (; vals, scale, times, tg, K = length(times))
end
# max over p and the points of |a - b|, relative to max|ψ_k| of b; NaN if an order is missing
function rel(a, b, k)
    (k <= a.K && k <= b.K) || return NaN
    Float64(
        maximum(maximum(abs, a.vals[(k, p)] - b.vals[(k, p)]) for p = 0:(k÷2)) / b.scale[k],
    )
end
row(a, b, ks) = join([@sprintf("%8.1e", rel(a, b, k)) for k in ks], " ")

function check_accept()
    println(
        "== accept: BigFloat(256), Z = 2, exact E, no free constants; max over p and 20 random points, relative to max|ψ_k|",
    )
    ref = run(New, BigFloat, 112, 12)
    for n in (64, 80)
        o = run(Old, BigFloat, n, 12)
        s = run(New, BigFloat, n, 12)
        @printf(
            "n = %d: chain to k = 12 took %.1f s (old), %.1f s (new, + %.1f s grid)\n",
            n,
            sum(o.times),
            sum(s.times),
            s.tg
        )
        println("  k   |old-new|  |old-ref|  |new-ref|   (ref: new, n = 112)")
        for k = 1:12
            @printf(
                " %2d   %8.1e   %8.1e   %8.1e\n",
                k,
                rel(o, s, k),
                rel(o, ref, k),
                rel(s, ref, k)
            )
        end
    end
end

function check_closed()
    println(
        "== closed: package closed forms at 20 random interior points, max |chain - package|",
    )
    for (T, n) in ((Float64, 64), (BigFloat, 64))
        Z, E, a21 = T(17) / 10, -T(22) / 10, T(31) / 100
        tol = T === Float64 ? 1e-14 : big"1e-40"
        pkg = [
            (1, 0) => (a, t) -> psi10(a, t; Z),
            (2, 1) => (a, t) -> psi21(a, t; Z),
            (2, 0) => (a, t) -> psi20(a, t; Z, E, a21),
            (3, 1) => (a, t) -> psi31(a, t; Z),
            (3, 0) => (a, t) -> psi30(a, t; Z, E, a21, rtol = tol),
            (4, 2) => (a, t) -> psi42(a, t; Z),
            (4, 1) => (a, t) -> psi41(a, t; Z, E, a21),
            (4, 0) => (a, t) -> psi40(a, t; Z, E, a21),
        ]
        for (name, M) in (("old", Old), ("new", New))
            g = M.SGrid(T, n)
            # a₂₁ is the coefficient of the l = 1 harmonic sin α cos θ at k = 2
            ψ = M.sfock(g; Z, E, kmax = 4, free = Dict((2, 1) => a21))
            print(T, " n = $n ", name, ":")
            for (key, f) in pkg
                T === BigFloat && key[1] == 4 && key[2] < 2 && continue  # Float64 quadratures
                np = key == (4, 0) ? 3 : length(pts)
                err = maximum(
                    abs(M.interp(g, ψ[key], T(a), T(t)) - f(T(a), T(t))) for
                    (a, t) in pts[1:np]
                )
                @printf("  ψ%d%d %.1e", key..., err)
            end
            println()
        end
    end
end

function check_cond()
    println(
        "== cond: old collocation matrices M_X = VΛV⁻¹ (Float64) and the new symmetric A = UΛUᵀ",
    )
    println("   n    k   cond₂(V_old)  ‖M_X‖₂    ‖V⁻¹MV-Λ‖/‖M‖   ‖A‖₂    ‖UᵀU-1‖")
    for n in (64, 96, 128, 192), k in (4, 20, 60, 120)
        g = Old.SGrid(Float64, n)
        DX = (2 / π) * g.D
        c = k * (k + 4)
        MX =
            Diagonal(cos.(g.X)) * DX^2 - Diagonal(sin.(g.X)) * DX +
            (c / 16) * Diagonal(cos.(g.X))
        λ, V = Old.refine_eigen(Matrix(MX))
        V = V ./ sqrt.(sum(abs2, V; dims = 1))
        gs = New.SGrid(Float64, n)
        A = (c / 16) .* gs.C[1] .- gs.K[1]
        _, U = New.symeigen(A)
        @printf(
            " %4d %4d   %8.2f    %8.1e    %8.1e     %8.1e  %8.1e\n",
            n,
            k,
            cond(V),
            opnorm(MX),
            opnorm(V \ (MX * V) - Diagonal(λ)) / opnorm(MX),
            opnorm(A),
            opnorm(U'U - I)
        )
    end
end

function check_resonance()
    println(
        "== resonance: resonant pairs by index, checked against the exact eigenvalues τ; k = 1..120 (BigFloat: k = 4, 20, 40, 60)",
    )
    println(
        "   resgap = max |λ_r + λ_r'| over the resonant pairs, gap = min over all other pairs",
    )
    for (T, ns) in ((Float64, (48, 64, 96, 128, 192)), (BigFloat, (96,)))
        for n in ns
            g = New.SGrid(T, n)
            go = Old.SGrid(Float64, n)
            kfail = 0
            koldfail = 0
            mingap = Inf
            worst = 0.0
            kres = 0   # largest k with resgap ≤ 1e3 eps ‖A‖ for all even orders up to it
            resolved = true
            ks = T === Float64 ? (1:120) : (4, 20, 40, 60)
            for k in ks
                try
                    o = New.SOps(g, k * (k + 4))
                    mingap = min(mingap, Float64(o.gap))
                    lmax = Float64(maximum(abs, o.λ[1]))
                    r = Float64(o.resgap) / (Float64(eps(T)) * lmax)
                    resolved = resolved && r <= 1e3
                    resolved && (kres = k)
                    resolved && (worst = max(worst, r))
                catch err
                    err isa ErrorException || rethrow()
                    kfail == 0 && (kfail = k)
                end
                if T === Float64 && koldfail == 0 && kfail == 0
                    try
                        oo = Old.SOps(go, k * (k + 4))
                        Old.resonant_mask(oo.λX, oo.λY, iseven(k) ? k ÷ 2 + 1 : 0)
                    catch err
                        err isa ErrorException || rethrow()
                        koldfail = k
                    end
                end
            end
            @printf(
                " %s n = %3d: at roundoff (resgap ≤ 1e3 eps |λ|max, worst %.0f) to k = %3d; index rule valid to k = %s; min gap %.3f; old resonant_mask %s\n",
                T,
                n,
                worst,
                kres,
                kfail == 0 ? string(last(ks)) : string(kfail - 1),
                mingap,
                T === Float64 ?
                (koldfail == 0 ? "passes to 120" : "errors at k = $koldfail") : "-"
            )
        end
    end
    # resonant eigenvalues are the largest ones: compare with the exact tridiagonal spectrum
    g = New.SGrid(BigFloat, 96)
    for k in (4, 20, 60)
        o = New.SOps(g, k * (k + 4))
        τ = New.resonant_eigenvalues(k ÷ 2)
        all = sort(vcat(o.λ...); rev = true)
        @printf(
            " k = %2d, n = 96, BigFloat: max |λ_r - τ_r| / τ_1 = %.1e over the %d largest eigenvalues; resgap %.1e, gap %.3f\n",
            k,
            Float64(maximum(abs.(all[1:(k÷2+1)] .- τ)) / τ[1]),
            k ÷ 2 + 1,
            Float64(o.resgap),
            Float64(o.gap)
        )
    end
end

function check_interp()
    println(
        "== interp: Float64 evaluation of ψ₁₀ and ψ₄₀ (n = 48) near the coalescences, error against",
    )
    println(
        "   BigFloat interpolation of the same grid values; old = acos map, new = cancellation-free map",
    )
    n = 48
    Z, E = 2, Float64(Eex)
    go = Old.SGrid(Float64, n)
    gs = New.SGrid(Float64, n)
    gob = Old.SGrid(BigFloat, n)
    gsb = New.SGrid(BigFloat, n)
    ψo = Old.sfock(go; Z, E, kmax = 4)
    ψs = New.sfock(gs; Z, E, kmax = 4)
    hp = π / 2
    cases = (
        ("r₁₂ → 0: α = π/2 + δ, θ = δ", δ -> (hp + δ, δ)),
        ("r₁ = -r₂: α = π/2 - δ, θ = π - 2δ", δ -> (hp - δ, π - 2δ)),
        ("collinear: α = 0.9, θ = δ", δ -> (0.9, δ)),
        ("r₁ → 0: α = π - δ, θ = 1.1", δ -> (π - δ, 1.1)),
    )
    for (name, f) in cases
        println("  ", name)
        println("      δ      old ψ₁₀   new ψ₁₀   old ψ₄₀   new ψ₄₀")
        for δ in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12)
            a, t = f(δ)
            @printf("    %.0e", δ)
            for key in ((1, 0), (4, 0))
                eo =
                    Old.interp(go, ψo[key], a, t) -
                    Old.interp(gob, BigFloat.(ψo[key]), big(a), big(t))
                es =
                    New.interp(gs, ψs[key], a, t) -
                    New.interp(gsb, BigFloat.(ψs[key]), big(a), big(t))
                @printf("  %8.1e  %8.1e", abs(eo), abs(es))
            end
            println()
        end
    end
end

function check_accuracy()
    ks = (4, 12, 24, 40, 50, 60)
    println(
        "== accuracy: Double64, Z = 2, exact E; relative error of ψ_kp (max over p and 20 points) at k = ",
        join(ks, ", "),
    )
    ref = run(New, Double64, 176, 60)
    runs = Dict()
    for n in (32, 48, 64, 80, 96, 128), (name, M) in (("old", Old), ("new", New))
        runs[(name, n)] = run(M, Double64, n, 60)
    end
    println(
        " truncation + roundoff, against the new solver at n = 176 (blank: chain stopped, harmonics unresolved)",
    )
    for n in (32, 48, 64, 80, 96, 128), name in ("old", "new")
        r = runs[(name, n)]
        @printf(
            "  %s n = %3d (reached k = %2d, %6.1f s): %s\n",
            name,
            n,
            r.K,
            sum(r.times),
            row(r, ref, ks)
        )
    end
    println(" roundoff alone: Float64 against Double64, same solver and n")
    for n in (64, 96, 128), (name, M) in (("old", Old), ("new", New))
        r = run(M, Float64, n, 60)
        @printf("  %s n = %3d: %s\n", name, n, row(r, runs[(name, n)], ks))
    end
    println(" roundoff alone: Double64 against BigFloat(256), same solver and n, k ≤ 40")
    for n in (64, 96), (name, M) in (("old", Old), ("new", New))
        b = run(M, BigFloat, n, 40)
        @printf(
            "  %s n = %3d (BigFloat chain %6.1f s): %s\n",
            name,
            n,
            sum(b.times),
            row(runs[(name, n)], b, ks)
        )
    end
    println(" run to k = 60 at n = 128 in Double64: old vs new")
    o = runs[("old", 128)]
    s = runs[("new", 128)]
    println("   k   max|ψ_k|   |old-new|  |old-ref|  |new-ref|   t_old(s)  t_new(s)")
    for k = 5:5:60
        @printf(
            "  %2d   %8.1e   %8.1e   %8.1e   %8.1e   %7.2f   %7.3f\n",
            k,
            s.scale[k],
            rel(o, s, k),
            rel(o, ref, k),
            rel(s, ref, k),
            o.times[k],
            s.times[k]
        )
    end
    @printf(
        "  total: old %.1f s, new %.1f s (+ %.1f s grid setup)\n",
        sum(o.times),
        sum(s.times),
        s.tg
    )
end

function check_timing()
    println(
        "== timing (one BLAS thread). ops = the per-order eigendecomposition (SOps; old also HBasis) at k = 20;",
    )
    println(
        "   order k = seconds for all of order k (ops + k÷2+1 solves); chain = orders 1..K",
    )
    for (T, K) in ((Float64, 40), (Double64, 40), (BigFloat, 12))
        for M in (Old, New)
            M.sfock(M.SGrid(T, 12); Z = 2, E = Eex, kmax = 4)
        end
        for n in (64, 96, 128)
            go = Old.SGrid(T, n)
            gs = New.SGrid(T, n)
            tgo = @elapsed Old.SGrid(T, n)
            tgs = @elapsed New.SGrid(T, n)
            to = minimum(
                @elapsed((Old.SOps(go, 480), Old.HBasis(go, 20))) for
                _ = 1:(T===BigFloat ? 1 : 3)
            )
            ts = minimum(@elapsed(New.SOps(gs, 480)) for _ = 1:3)
            o = run(Old, T, n, K)
            s = run(New, T, n, K)
            @printf(
                " %-8s n = %3d  grid %.3f / %.3f   ops %.4f / %.4f (×%.0f)   order %d: %.4f / %.4f (×%.0f)   chain to %d: %.2f / %.2f (×%.1f)\n",
                T,
                n,
                tgo,
                tgs,
                to,
                ts,
                to / ts,
                K,
                o.times[K],
                s.times[K],
                o.times[K] / s.times[K],
                K,
                sum(o.times),
                sum(s.times),
                sum(o.times) / sum(s.times)
            )
        end
    end
end

for s in sections
    getfield(Main, Symbol("check_", s))()
end
