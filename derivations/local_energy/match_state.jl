# Root of the matching condition on the shell ρ0 for the states listed, with the constants
# a_kl at the root and the outer Cauchy data in channel space.
#
# Everything is `../excited/roots.jl` (same inner shell data `exc`, same outer settings
# BASE); the only addition is one more evaluation of the matching problem exactly at the
# root, whose null vector c gives a_j = c[j+1]/c[1] and the channel vector F = F_in c / c[1]
# that starts the outer solution.
#
# Projection quadrature: the matching in ../excited projects the inner function on the
# channel basis with composite Gauss-Legendre panels p = 20, J = 5 (`quadnodes`). That does
# not resolve P̃_l for l ≳ 30: at l_max = 40 the blocks l ≥ 32 of F come out as quadrature
# noise (2.8e-5 at l = 40 against a true 1e-8; see README). The root does not feel it (the
# rows are the 110 lowest adiabatic channels), the pointwise outer function does. Default
# here: p = 24, J = 8, converged against p = 32, J = 10.
# usage: julia -t 10 --project=../matching match_state.jl L [ρ0 p J]
# writes data/match_L$L.jls: one entry per state (1¹S, 2¹S)
include(joinpath(@__DIR__, "..", "excited", "match_exc.jl"))
BLAS.set_num_threads(1)
const REFS = [-2.903724377034120, -2.145974046054417]
# starting values: the refined roots of the scan in ../excited (logs/next_roots.txt)
const START = [-2.903724365091, -2.145974021264]

function main(L, ρ0, p, J)
    sh = loadshell(TAG)
    c = (; BASE..., L, K = maximum(sh.Ks), kfree = sh.kfree, Nr = 110)
    oc = NamedTuple{keys(BASE)}(c)
    shells = [i for i in eachindex(sh.ρs) if Float64(sh.ρs[i]) == ρ0]
    t0 = time()
    inn = Inner(sh, HSCC.System(c.L, c.N), shells, NODES; K = c.K, kfree = c.kfree, p, J)
    o = Outer([ρ0]; oc...)
    X = rows(o, c.Nr)
    δmin = [2e-7 * min(1.0, (2 * sqrt(2 * (-2 - E)))^3) for E in START]
    rs = refine_many(o, inn, X, START, fill(1e-6, 2); δmin)
    Es = [r[1].E for r in rs]
    Ys = outerY_batch(o, Es)
    nc = count(f -> f[1] <= c.kfree, sh.frees)
    out = []
    for (s, E) in enumerate(Es)
        F, G = inner_at(inn, 1, E)
        m = matchone(F, G, Ys[s][1], X[1], ρ0; graph = true)
        a = m.c[2:end] ./ m.c[1]
        Fc = F * m.c ./ m.c[1]
        Gc = G * m.c ./ m.c[1]
        @printf(
            "L=%d ρ0=%.1f quad %d,%d state %d  E = %.13f  E-ref = %+.3e  σ=%.2e (parabola %.2e) σ2=%.2e Rg=%.2e  cancel=%.2e  a21=%+.10f  %.0f s\n",
            L,
            ρ0,
            p,
            J,
            s,
            E,
            E - REFS[s],
            m.σ,
            rs[s][1].σ,
            m.σ2,
            m.rg,
            cancellation(inn, 1, E, m.c),
            Float64(a[1]),
            time() - t0
        )
        push!(
            out,
            (;
                state = s,
                E,
                ρ0,
                config = c,
                frees = sh.frees[1:nc],
                a,
                F = Float64.(Fc),
                G = Float64.(Gc),
                Y = Ys[s][1],
                σ = m.σ,
            ),
        )
    end
    out
end

if abspath(PROGRAM_FILE) == @__FILE__()
    L = parse(Int, ARGS[1])
    ρ0 = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 3.0
    p, J = length(ARGS) > 3 ? parse.(Int, ARGS[3:4]) : (24, 8)
    out = main(L, ρ0, p, J)
    tag = (ρ0 == 3.0 ? "" : "_r$(ρ0)") * ((p, J) == (24, 8) ? "" : "_q$(p)_$(J)")
    serialize(joinpath(@__DIR__, "data", "match_L$(L)$(tag).jls"), out)
end
