# Internal convergence of the map-B series of the decay-fitted function: the same Ψ from
# different maps and truncations (no reference function involved), and against the plain
# Fock sum where that is exact (ρ ≤ 3, K = 96).
# usage: julia --project=../matching selfcheck.jl fitname > out_selfcheck.txt
include("series.jl")
function selfcheck(name)
    F = deserialize(joinpath(datadir(), "rays_fit_$name.jls"))
    ρs = [1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 20.0, 28.0]
    sets = [(0.5, 80), (0.5, 64), (1.0, 40), (1.0, 32), (1.5, 26), (2.0, 17)]
    println(
        "decay fit $name: relative difference of Ψ_N(c) from the first column's series (c = 0.5, N = 80)",
    )
    for i in (1, 2, 3, 4, 5, 6, 7, 8)
        φ, θ = Rm.rays[i]
        s = sdir(φ)
        @printf("\nray %d (φ = %.3f, θ12 = %.1f)\n", i, φ, θ)
        println("ρ                 ", join((@sprintf("%8g", ρ) for ρ in ρs), " "))
        vals = map(sets) do (c, N)
            b = coeffs(F.vals[i], c, φ)
            [partial_sums(b, c, s, GAMMA, ρ)[N+1] for ρ in ρs]
        end
        println(
            "Ψ (c=0.5, N=80)   ",
            join((@sprintf("%8.1e", Float64(v)) for v in vals[1]), " "),
        )
        println(
            "g = e^{sρ}(1-x)^γΨ ",
            join(
                (
                    @sprintf(
                        "%8.5f",
                        Float64(
                            vals[1][j] *
                            exp(big(s) * ρ) *
                            (1 - xofρ(big(ρ), big(0.5)))^GAMMA,
                        )
                    ) for (j, ρ) in enumerate(ρs)
                ),
                " ",
            ),
        )
        println(
            "plain K=96        ",
            join(
                (
                    ρ <= 4 ? e1(big(fock_sum(F.vals[i], Double64(ρ))) / vals[1][j] - 1) :
                    "        " for (j, ρ) in enumerate(ρs)
                ),
                " ",
            ),
        )
        for (q, (c, N)) in enumerate(sets)
            q == 1 && continue
            println(
                rpad("c=$c, N=$N", 18),
                join((e1(vals[q][j] / vals[1][j] - 1) for j in eachindex(ρs)), " "),
            )
        end
        j0 = [findfirst(==(ρ), refs.ρs) for ρ in ρs]
        println(
            rpad("outer (cc)", 18),
            join(
                (
                    ρ < 3 ? "        " : e1(refs.outer[i, j0[j]] / vals[1][j] - 1) for
                    (j, ρ) in enumerate(ρs)
                ),
                " ",
            ),
        )
        hs = hylscale(F.vals)[1]
        println(
            rpad("Hylleraas 504", 18),
            join(
                (e1(hs * refs.hyl[i, j0[j]] / vals[1][j] - 1) for (j, ρ) in enumerate(ρs)),
                " ",
            ),
        )
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && selfcheck(ARGS[1])
