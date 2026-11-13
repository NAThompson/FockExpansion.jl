# Inner (Fock) solution on hyperspherical shells.
#
# At fixed E, Ψ_in = Φ₀ + Σ_j a_j Φ_j is affine in the free constants a_j = a_{k,l}
# (coefficient of the harmonic Y_kl in ψ_k0; singlet: k even, k/2 - l even). Φ₀ is the chain
# with all constants zero and Φ_j the difference of the chain with a_j = 1 and Φ₀. Each chain
# is summed on the fly at the nodes of a coarse m × m Gauss-Legendre grid in (X, Y) (tensor
# grid, so the evaluation is B ψ_kp Bᵀ with one m × n barycentric matrix B):
#   Ψ(ρ)   = Σ ρ^k L^p ψ_kp,                 L = log ρ,
#   ∂_ρΨ   = Σ ρ^{k-1} (k L^p + p L^{p-1}) ψ_kp.
# Partial sums are stored at every K in `Ks`, so the truncation error is measured, not assumed.
#
# usage: julia -t 10 --project=. shell.jl tag T n kfree m "K1,K2,.." "ρ1,ρ2,.." "E1,E2,.."
# writes cache/tag.jls  (cache = $FOCK_MATCHING_CACHE or tempdir()/fock_matching)
using DoubleFloats, Printf, LinearAlgebra, Serialization
include(joinpath(@__DIR__, "..", "k4", "fock_spectral.jl"))

cachedir() = get(ENV, "FOCK_MATCHING_CACHE", joinpath(tempdir(), "fock_matching"))
singlet_constants(kfree) = [(k, l) for k = 2:2:kfree for l = 0:(k÷2) if iseven(k ÷ 2 - l)]

# Partial sums of value and ρ-derivative: out[iK][iρ] = (V, D), m × m matrices.
function shell_chain(g::SGrid{T}, B, E, free, Ks, ρs) where {T}
    m = size(B, 1)
    Bt = permutedims(B)
    V = [zeros(T, m, m) for _ in ρs]
    D = [zeros(T, m, m) for _ in ρs]
    for v in V
        fill!(v, 1)             # ψ₀₀ = 1
    end
    out = Dict{Int,Any}()
    sfock(
        g;
        Z = 2,
        E,
        kmax = maximum(Ks),
        free,
        keep = 2,
        onk = (k, ψ, t) -> begin
            for p = 0:(k÷2)
                G = B * ψ[(k, p)] * Bt
                for (r, ρ) in enumerate(ρs)
                    L = log(ρ)
                    V[r] .+= (ρ^k * L^p) .* G
                    D[r] .+= (ρ^(k - 1) * (k * L^p + (p > 0 ? p * L^(p - 1) : 0))) .* G
                end
            end
            k in Ks && (out[k] = (deepcopy(V), deepcopy(D)))
        end,
    )
    out
end

function shell_main(args)
    tag = args[1]
    T = args[2] == "Double64" ? Double64 : Float64
    n, kfree, m = parse.(Int, args[3:5])
    Ks = parse.(Int, split(args[6], ","))
    ρs = T.(parse.(BigFloat, split(args[7], ",")))
    Es = parse.(BigFloat, split(args[8], ","))
    g = SGrid(T, n)
    gc = SGrid(T, m)
    B = reduce(vcat, [permutedims(baryrow(g, x)) for x in gc.x])
    frees = singlet_constants(kfree)
    jobs = [(iE, j) for iE in eachindex(Es) for j = 0:length(frees)]
    res = Dict{Tuple{Int,Int},Any}()
    lk = ReentrantLock()
    t0 = time()
    Threads.@threads :dynamic for (iE, j) in jobs
        free = Dict{Tuple{Int,Int},Any}()
        j > 0 && (free[frees[j]] = 1)
        r = shell_chain(g, B, T(Es[iE]), free, Ks, ρs)
        lock(lk) do
            res[(iE, j)] = r
            length(res) % 20 == 0 && (
                @printf("%d / %d chains, %.0f s\n", length(res), length(jobs), time() - t0);
                flush(stdout)
            )
        end
    end
    # responses: subtract the base chain
    data = Dict{Tuple{Int,Int,Int},Any}()   # (iE, K, iρ) => (V, D) arrays m × m × (1 + nfree)
    for iE in eachindex(Es), K in Ks, r in eachindex(ρs)
        V = zeros(T, m, m, length(frees) + 1)
        D = zeros(T, m, m, length(frees) + 1)
        for j = 0:length(frees)
            v, d = res[(iE, j)][K]
            V[:, :, j+1] = j == 0 ? v[r] : v[r] - res[(iE, 0)][K][1][r]
            D[:, :, j+1] = j == 0 ? d[r] : d[r] - res[(iE, 0)][K][2][r]
        end
        data[(iE, K, r)] = (V, D)
    end
    mkpath(cachedir())
    file = joinpath(cachedir(), tag * ".jls")
    serialize(
        file,
        (;
            T = string(T),
            n,
            kfree,
            m,
            Ks,
            ρs,
            Es,
            frees,
            data,
            α = gc.α,
            β = gc.β,
            W = gc.W,
        ),
    )
    @printf("wrote %s (%.0f s)\n", file, time() - t0)
end

abspath(PROGRAM_FILE) == @__FILE__() && shell_main(ARGS)
