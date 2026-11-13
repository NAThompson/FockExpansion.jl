# Shared loaders for the local-energy study: the matched function of a state at a given
# l_max (inner Fock function + outer function), and the Hylleraas comparison functions.
include("outerfn.jl")
include("inner.jl")
include("hyl.jl")
const ELREF = [-2.903724377034120, -2.145974046054417]
const KMATCH = 70                       # truncation of the inner series used in the match
matchdata(state, L) = deserialize(joinpath(@__DIR__, "data", "match_L$L.jls"))[state]
# Ψ_in and ∂ρΨ_in at radius ρ on the (X, Y) grid of the fields.
function shellgrid(f::InnerFn{T}, ρ; K = KMATCH) where {T}
    ρ = T(ρ)
    L = log(ρ)
    V = zeros(T, f.g.n, f.g.n)
    for (i, (k, p)) in enumerate(f.kp)
        k > K && continue
        V .+= (ρ^k * L^p) .* view(f.ψ, :, :, i)
    end
    V
end
# Channel vector of the inner function on the shell,
#   F = ρ0^{5/2} ∫ Ψ_in sin φ cos φ g_k(φ) P̃_l(x) dφ dx,
# from the full angular fields with a quadrature that resolves P̃_l up to l_max = 40. The
# matching run projects coarse shell data with p = 20 or 24 points per panel; that is enough
# for the root but leaves the blocks l ≳ 30 of F wrong by up to 2.8e-5 (p = 20) or 1e-8
# (p = 24), which the pointwise outer function shows. Composite Gauss-Legendre, p points on
# panels halving J times towards φ = π/4 and θ = 0.
function fine_projection(f::InnerFn, L, N, ρ0; p = 48, J = 8)
    V = shellgrid(f, ρ0)
    φs, wφ, θs, wθ = quadnodes(; p, J)
    nφ = length(φs)
    vals = zeros(nφ, length(θs))
    Threads.@threads for q in CartesianIndices(vals)
        vals[q] = Float64(interp(f.g, V, 2φs[q[1]], θs[q[2]]))
    end
    F = zeros((L + 1) * N)
    G = reduce(
        hcat,
        [HSCC.gbasis(N, φ)[1] .* (wφ[i] * sin(φ) * cos(φ)) for (i, φ) in enumerate(φs)],
    )   # N × nφ
    GV = G * vals                                                                                        # N × nθ
    for (j, θ) in enumerate(θs)
        P = HSCC.plegendre(L, cos(θ))
        for l = 0:L
            F[(l*N+1):((l+1)*N)] .+= (wθ[j] * sin(θ) * P[l+1]) .* view(GV, :, j)
        end
    end
    ρ0^2.5 .* F
end
const EXTRA = [4.0, 3 * sqrt(2.0), 5.0, 6.0]        # radii of the cuts, inserted in the near grid
outer_file(state, L, η) = joinpath(
    @__DIR__,
    "data",
    "outer_s$(state)_L$(L)" * (η == 0.01 ? "" : "_eta$(η)") * ".jls",
)
function F0_fine(state, L, m, f)
    file = joinpath(@__DIR__, "data", "F0_s$(state)_L$(L).jls")
    isfile(file) && return deserialize(file)
    F = fine_projection(f, L, m.config.N, m.ρ0)
    F40 = fine_projection(f, L, m.config.N, m.ρ0; p = 40, J = 7)
    @printf(
        "F0 state %d L=%d: |F(48,8) - F(40,7)|/|F| = %.1e, |F - F_match|/|F| = %.1e, top-l block %.1e against %.1e\n",
        state,
        L,
        norm(F - F40) / norm(F),
        norm(F - m.F) / norm(F),
        norm((F-m.F)[(end-m.config.N+1):end]),
        norm(F[(end-m.config.N+1):end])
    )
    serialize(file, F)
    F
end
# Outer function (cached in data/): near grid with the radii of the cuts inserted.
function outer_fn(state, L, m, f; η = 0.01)
    file = outer_file(state, L, η)
    isfile(file) && return deserialize(file)
    F0 = F0_fine(state, L, m, f)
    m = merge(m, (; config = merge(m.config, (; η))))
    t0 = time()
    nb = BLAS.get_num_threads()
    BLAS.set_num_threads(8)
    of = OuterFn(m; extra = EXTRA, keepY = EXTRA, F0)
    BLAS.set_num_threads(nb)
    @printf(
        "outer state %d L=%d η=%g: %d near points, %d far points, Y0err %.1e, lost %.1e, %.0f s\n",
        state,
        L,
        η,
        length(of.gA),
        length(of.gB),
        of.Y0err,
        of.lostA,
        time() - t0
    )
    serialize(file, of)
    of
end
function ours(state, L; n = 128, tag = "", η = 0.01)
    m = matchdata(state, L)
    kmax = (L == 40 && n == 128 && tag == "") ? 80 : 70
    f = inner_fn("s$(state)_L$(L)$(tag)", m.E, nothing; n, kmax)
    (; m, f, of = outer_fn(state, L, m, f; η), F0 = F0_fine(state, L, m, f))
end
# inner function at a list of directions (φ, θ), threaded: coefficient sets for inner_point
directions(f, dirs) = (
    out = Vector{Any}(undef, length(dirs));
    Threads.@threads :dynamic for i in eachindex(dirs)
        out[i] = angle_coeffs(f, 2 * dirs[i][1], dirs[i][2])
    end;
    out
)
const HYLS = (4, 8, 10, 12)
hyls() = [hyl_fn(Ω) for Ω in HYLS]

if abspath(PROGRAM_FILE) == @__FILE__()
    # builds the outer functions: julia -t 8 --project=../matching le.jl
    for (state, L, η) in [
        (s, L, 0.01) for L in (16, 24, 32, 40) for s in (1, 2) if !(s == 2 && L in (24, 32))
    ]
        ours(state, L; η)
        flush(stdout)
    end
    for (state, L) in ((1, 16), (1, 40), (2, 40))
        ours(state, L; η = 0.005)
        flush(stdout)
    end
end
