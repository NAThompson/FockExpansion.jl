# One chain at the energy and constants of a decay fit, and its field values on the rays of
# rays.jl. usage: julia -t 8 --project=../matching build_fit.jl stage ic γ n1 n2 [n K]
#   → data/fit_<stage>_c<c>_<n1>_<n2>.jls (E, constants), data/rays_fit_<…>.jls
include("decay.jl")
include("rays.jl")
function build_fit(stage, ic, γ, win; n = 128, K = 80, s = :dir)
    d = loadstage(stage)
    r = decay_fit(d; ic, s, γ, win)
    name = @sprintf("%s_c%g_%d_%d", stage, d.cs[ic], first(win), last(win))
    @printf(
        "%s: E* = %.14f  (E* - E_ref = %+.2e)  R = %.2e  a21 = %.13f\n",
        name,
        Float64(r.E),
        Float64(r.E - EREF),
        Float64(r.R),
        Float64(r.sol.a[1])
    )
    serialize(
        joinpath(datadir(), "fit_$name.jls"),
        (;
            E = r.E,
            a = r.sol.a,
            frees = r.frees,
            R = r.R,
            S = r.S,
            c = d.cs[ic],
            win,
            γ,
            s,
        ),
    )
    free = Dict{Tuple{Int,Int},Any}(f => a for (f, a) in zip(r.frees, r.sol.a))
    g = SGrid(Double64, n)
    t0 = time()
    ψ = sfock(g; Z = ZN, E = r.E, kmax = K, free)
    serialize(
        joinpath(datadir(), "rays_fit_$name.jls"),
        (; rays = RAYS, vals = ray_values(g, ψ, RAYS), E = r.E, n, K),
    )
    @printf("chain n = %d, K = %d: %.0f s\n", n, K, time() - t0)
end
if abspath(PROGRAM_FILE) == @__FILE__()
    stage = ARGS[1]
    ic = parse(Int, ARGS[2])
    γ = parse(Float64, ARGS[3])
    win = parse(Int, ARGS[4]):parse(Int, ARGS[5])
    n, K = length(ARGS) > 5 ? parse.(Int, ARGS[6:7]) : (128, 80)
    build_fit(stage, ic, γ, win; n, K)
end
