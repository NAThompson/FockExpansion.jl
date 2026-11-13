# Map-B coefficients of the whole inner family, for the decay condition.
#
# At fixed E the Fock function is affine in the free constants, Ψ = Φ₀ + Σ_j a_j Φ_j. For
# every column (Φ₀ and each Φ_j) the plain coefficients u_n = [x^n] Φ, x = (ρ - c)/(ρ + c),
# are accumulated order by order during the chain at the nodes of an m × m Gauss-Legendre
# grid in the solver's (X, Y) chart (the nodes of ../matching/shell.jl), for several c at
# once:  u_n = Σ_{k ≤ K, p} ψ_kp(Ω) [x^n](ρ^k log^p ρ).
# The table [x^n](ρ^k log^p ρ) is computed in BigFloat and rounded. Partial sums in K are
# stored at every K in `Ks`, so the truncation is measured.
#
# usage: julia -t 8 --project=../matching coeffs.jl tag n kfree m N "K1,K2" "c1,c2,.." "E1,E2,.."
# writes cache/mapped_<tag>.jls  (cache = $FOCK_MATCHING_CACHE or tempdir()/fock_matching)
include("mapped.jl")

function coeff_chain(g::SGrid{T}, B, half, E, free, Ks, tabs, N) where {T}
    Bt = permutedims(B)
    nh = length(half)
    U = [zeros(T, nh, N + 1) for _ in tabs]
    for (U1, tab) in zip(U, tabs)
        U1 .+= permutedims(tab[(0, 0)])     # ψ₀₀ = 1
    end
    out = Dict{Int,Any}()
    sfock(
        g;
        Z = ZN,
        E,
        kmax = maximum(Ks),
        free,
        keep = 2,
        onk = (k, ψ, t) -> begin
            for p = 0:(k÷2)
                G = (B*ψ[(k, p)]*Bt)[half]
                for (U1, tab) in zip(U, tabs)
                    t1 = tab[(k, p)]
                    @inbounds for n = 1:(N+1), i = 1:nh
                        U1[i, n] += G[i] * t1[n]
                    end
                end
            end
            k in Ks && (out[k] = deepcopy(U))
        end,
    )
    out
end

function coeff_main(args)
    tag = args[1]
    T = Double64
    n, kfree, m, N = parse.(Int, args[2:5])
    Ks = parse.(Int, split(args[6], ","))
    cs = parse.(Float64, split(args[7], ","))
    Es = parse.(BigFloat, split(args[8], ","))
    g = SGrid(T, n)
    gc = SGrid(T, m)
    B = reduce(vcat, [permutedims(baryrow(g, x)) for x in gc.x])
    half = [i for i in LinearIndices(gc.α) if gc.α[i] <= T(π) / 2]
    tabs = setprecision(BigFloat, 320) do
        [Dict(kp => T.(v) for (kp, v) in mobius_table(BigFloat(c), maximum(Ks), N)) for c in cs]
    end
    frees = singlet_constants(kfree)
    jobs = [(iE, j) for iE in eachindex(Es) for j = 0:length(frees)]
    res = Dict{Tuple{Int,Int},Any}()
    lk = ReentrantLock()
    t0 = time()
    Threads.@threads :dynamic for (iE, j) in jobs
        free = Dict{Tuple{Int,Int},Any}()
        j > 0 && (free[frees[j]] = 1)
        r = coeff_chain(g, B, half, T(Es[iE]), free, Ks, tabs, N)
        lock(lk) do
            res[(iE, j)] = r
            length(res) % 20 == 0 && (
                @printf("%d / %d chains, %.0f s\n", length(res), length(jobs), time() - t0);
                flush(stdout)
            )
        end
    end
    # U[(iE, K, ic)]: nodes × (N + 1) × (1 + constants); columns 2… are responses
    U = Dict{Tuple{Int,Int,Int},Array{T,3}}()
    for iE in eachindex(Es), K in Ks, ic in eachindex(cs)
        A = zeros(T, length(half), N + 1, length(frees) + 1)
        for j = 0:length(frees)
            A[:, :, j+1] =
                j == 0 ? res[(iE, 0)][K][ic] : res[(iE, j)][K][ic] - res[(iE, 0)][K][ic]
        end
        U[(iE, K, ic)] = A
    end
    mkpath(cachedir())
    file = joinpath(cachedir(), "mapped_" * tag * ".jls")
    φ = Float64.(gc.α[half]) ./ 2
    # θ12 from β: cos β = sin α cos θ
    θ = [acos(clamp(Float64(cos(gc.β[i]) / sin(gc.α[i])), -1, 1)) for i in half]
    serialize(
        file,
        (; n, kfree, m, N, Ks, cs, Es, frees, U, φ, θ, W = Float64.(gc.W[half])),
    )
    @printf("wrote %s (%.0f s)\n", file, time() - t0)
end

abspath(PROGRAM_FILE) == @__FILE__() && coeff_main(ARGS)
