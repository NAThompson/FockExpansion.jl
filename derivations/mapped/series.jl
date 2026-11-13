# Map B on the rays of rays.jl: coefficients b_n of g = e^{sρ}(1 - x)^γ Ψ, x = (ρ - c)/(ρ + c),
# their size against n, and the partial sums against the reference functions.
#
# The b_n are a re-expansion of the truncated Fock series (K = 80 or 96; the table of
# [x^n](ρ^k log^p ρ) is exact, 256-bit). What re-expansion can deliver is measured by
# scaling: K against K - 10 (truncation), angular grid n = 96/128/160 (accuracy of the
# fields), and the constants (matched l ≤ 16/32/40, and the decay fit).
# usage: julia --project=../matching series.jl [fitname] > out_series.txt
include("decay.jl")
setprecision(BigFloat, 256)
const Rm = deserialize(joinpath(datadir(), "rays.jls"))
const refs = deserialize(joinpath(datadir(), "refs.jls"))
const NB = 80
const RHO = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0, 20.0]
const J = [findfirst(==(ρ), refs.ρs) for ρ in RHO]
e1(x) = @sprintf("%8.1e", Float64(abs(x)))

kmax(v) = maximum(first, keys(v))
function coeffs(
    v,
    c,
    φ;
    K = kmax(v),
    s = sdir(φ),
    γ = GAMMA,
    tab = mobius_table(BigFloat(c), K, NB),
)
    dress(mobius_coeffs(v, tab, NB; K), c, s, γ)
end
# global scale of the Hylleraas function: median of Fock/Hylleraas at ρ = 1 over the rays
function hylscale(vals)
    r = [
        Float64(fock_sum(vals[i], Double64(1))) / refs.hyl[i, J[1]] for i in eachindex(vals)
    ]
    sort(r)[length(r)÷2+1], (maximum(r) - minimum(r)) / r[1]
end

function report(
    name,
    vals,
    cs;
    Ns = (20, 30, 40, 50, 64, 80),
    rays = eachindex(Rm.rays),
    other = nothing,
)
    hs, spread = hylscale(vals)
    println(
        "\n# constants: $name   (Hylleraas scale $(hs), spread over rays $(e1(spread)))",
    )
    for c in cs
        Kv = kmax(vals[1])
        tab = mobius_table(BigFloat(c), Kv, NB)
        for i in rays
            φ, θ = Rm.rays[i]
            s = sdir(φ)
            b = coeffs(vals[i], c, φ; K = Kv, tab)
            bt = coeffs(vals[i], c, φ; K = Kv - 10, tab)
            b70 = coeffs(vals[i], c, φ; K = 70, tab)
            @printf(
                "\n## c = %g, ray %d (φ = %.3f, θ12 = %.1f), s = %.4f, γ = %.4f\n",
                c,
                i,
                φ,
                θ,
                s,
                GAMMA
            )
            ns = (0, 1, 2, 4, 6, 8, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80)
            println("n            ", join((@sprintf("%8d", n) for n in ns), " "))
            println("|b_n|        ", join((e1(b[n+1]) for n in ns), " "))
            println(
                rpad("|Δ K $(Kv-10)/$Kv|", 13),
                join((e1(b[n+1] - bt[n+1]) for n in ns), " "),
            )
            if other !== nothing
                for (nm, vo) in other
                    bo = coeffs(vo[i], c, φ; K = 70, tab)
                    println(
                        rpad("|Δ $nm|", 13),
                        join((e1(b70[n+1] - bo[n+1]) for n in ns), " "),
                    )
                end
            end
            println("ρ                    ", join((@sprintf("%8g", ρ) for ρ in RHO), " "))
            println(
                "x                    ",
                join((@sprintf("%8.4f", xofρ(ρ, c)) for ρ in RHO), " "),
            )
            P = [partial_sums(b, c, s, GAMMA, ρ) for ρ in RHO]
            ref(j) =
                RHO[j] <= 3 ? big(fock_sum(vals[i], Double64(RHO[j]))) :
                big(refs.outer[i, J[j]])
            for N in Ns
                println(
                    rpad("err N=$N vs F/outer", 21),
                    join((e1(P[j][N+1] / ref(j) - 1) for j in eachindex(RHO)), " "),
                )
            end
            N = Ns[end-2]
            println(
                rpad("err N=$N vs Hyl 504", 21),
                join(
                    (e1(P[j][N+1] / (hs * refs.hyl[i, J[j]]) - 1) for j in eachindex(RHO)),
                    " ",
                ),
            )
            println(
                rpad("outer vs Hyl 504", 21),
                join(
                    (
                        RHO[j] < 3 ? "        " :
                        e1(refs.outer[i, J[j]] / (hs * refs.hyl[i, J[j]]) - 1) for
                        j in eachindex(RHO)
                    ),
                    " ",
                ),
            )
            println(
                rpad("Hyl 322 vs 504", 21),
                join(
                    (
                        e1(
                            refs.hyl10[i, J[j]] / refs.hyl[i, J[j]] * refs.hyl[i, J[1]] /
                            refs.hyl10[i, J[1]] - 1,
                        ) for j in eachindex(RHO)
                    ),
                    " ",
                ),
            )
            # cancellation: largest term over the sum
            x = [xofρ(big(ρ), big(c)) for ρ in RHO]
            println(
                rpad("max term/sum (N=$N)", 21),
                join(
                    (
                        e1(
                            maximum(abs(b[n+1]) * x[j]^n for n = 0:N) /
                            abs(sum(b[n+1] * x[j]^n for n = 0:N)),
                        ) for j in eachindex(RHO)
                    ),
                    " ",
                ),
            )
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__()
    vm = Rm.vals[("s1_L40", 128, 80)]
    others = [
        ("grid 96", Rm.vals[("s1_L40", 96, 70)]),
        ("grid 160", Rm.vals[("s1_L40", 160, 70)]),
        ("l≤32", Rm.vals[("s1_L32", 128, 70)]),
        ("l≤16", Rm.vals[("s1_L16", 128, 70)]),
    ]
    rays = (1, 2, 4, 5)
    if isempty(ARGS)
        report(
            "matched, l ≤ 40 (../local_energy)",
            vm,
            (0.5, 1.0, 2.0);
            rays,
            other = others,
        )
    else
        for nm in ARGS
            F = deserialize(joinpath(datadir(), "rays_fit_$nm.jls"))
            report(
                "decay fit $nm, E = $(Float64(F.E))",
                F.vals,
                (0.5, 1.0, 2.0);
                rays,
                other = [("matched", vm)],
            )
        end
    end
end
