# Runs the Fock chains at the matched energies with the matched constants (cached).
# usage: julia -t 6 --project=../matching build_inner.jl
#   s1_L40, s2_L40  main functions (kmax = 80; the match used K = 70)
#   s1_L16, _L24, _L32, s2_L16   constants and E of the matches at lower l_max
#   s1_L40_pert     every constant multiplied by 1 + 1e-3 ξ, ξ uniform in (-1, 1) (seed 1)
#   n = 96, 160     the angular grid of the main ground-state function changed
include("inner.jl")
using Random
BLAS.set_num_threads(1)
ld(L) = deserialize(joinpath(@__DIR__, "data", "match_L$L.jls"))
consts(m) = Dict(zip(m.frees, m.a))
function variants()
    m40 = ld(40)
    m16 = ld(16)
    rng = MersenneTwister(1)
    pert = Dict(
        k => v * (1 + 1e-3 * (2rand(rng) - 1)) for (k, v) in sort(collect(consts(m40[1])))
    )
    [
        ("s1_L40", m40[1].E, consts(m40[1]), 128, 80),
        ("s2_L40", m40[2].E, consts(m40[2]), 128, 80),
        ("s1_L16", m16[1].E, consts(m16[1]), 128, 70),
        ("s1_L24", ld(24)[1].E, consts(ld(24)[1]), 128, 70),
        ("s1_L32", ld(32)[1].E, consts(ld(32)[1]), 128, 70),
        ("s2_L16", m16[2].E, consts(m16[2]), 128, 70),
        ("s1_L40_pert", m40[1].E, pert, 128, 70),
        ("s1_L40", m40[1].E, consts(m40[1]), 96, 70),
        ("s1_L40", m40[1].E, consts(m40[1]), 160, 70),
    ]
end
if abspath(PROGRAM_FILE) == @__FILE__()
    vs = variants()
    Threads.@threads :dynamic for v in vs
        tag, E, a, n, kmax = v
        file = joinpath(lecache(), "le_inner_$(tag)_n$(n)_K$(kmax).jls")
        isfile(file) && continue
        t0 = time()
        g = SGrid(Double64, n)
        d = sfock(g; Z = 2, E = Double64(E), kmax, free = Dict{Tuple{Int,Int},Any}(a))
        serialize(file, d)
        @printf("chain %s n=%d K=%d: %.0f s\n", tag, n, kmax, time() - t0)
        flush(stdout)
    end
end
