# Map A: x = ρ/(ρ + c), centred at ρ = 0, logarithms kept explicit.
#
#   e^{κρ}Ψ = Σ_p L^p Σ_n d_pn x^n,   L = log ρ,
#   d_p = (Σ_k ψ_kp c^k x^k (1 - x)^{-k}) ⊛ exp(κc x/(1 - x)).
# d_pn involves only ψ_kp with k ≤ n, so this is an exact re-expansion of the Fock series
# truncated at K = N (not a solution of a recurrence in x; the two are the same numbers,
# because Σ_n d_pn x^n = e^{κρ}F_p(ρ), F_p = Σ_k ρ^k ψ_kp, holds identically in x).
# Measured here, on the rays of rays.jl, with the matched constants (l ≤ 40):
#   cancellation  C = max_{n,p}|d_pn x^n L^p| / |e^{κρ}Ψ|      (plain: max|ψ_kp ρ^k L^p|/|Ψ|)
#   logs summed   Cn = max_n |x^n Σ_p L^p d_pn| / |e^{κρ}Ψ|
#   sector floor  max_p |L^p F_p| / |Ψ|     (independent of map and prefactor)
#   error of the partial sum N = 80 against the reference.
# Reference Ψ: Fock sum (K = 80) for ρ ≤ 3, close-coupling outer function beyond.
# usage: julia --project=../matching origin.jl > out_origin.txt
include("mapped.jl")
setprecision(BigFloat, 400)
const R = deserialize(joinpath(datadir(), "rays.jls"))
const refs = deserialize(joinpath(datadir(), "refs.jls"))
const NA = 80
const v = R.vals[("s1_L40", 128, 80)]
binomb(n, k) = k < 0 || k > n ? big(0) : binomial(big(n), big(k))

# sector series S[p + 1][n + 1] = [x^n] Σ_k ψ_kp ρ^k, ρ = c x/(1 - x)
function sectors_x(vr, c)
    S = [zeros(BigFloat, NA + 1) for _ = 0:(NA÷2)]
    for ((k, p), val) in vr
        k > NA && continue
        for n = max(k, 0):NA
            S[p+1][n+1] +=
                big(val) * big(c)^k * (k == 0 ? (n == 0 ? 1 : 0) : binomb(n - 1, n - k))
        end
    end
    S
end
# dressed plain coefficients φ_kp = Σ_j κ^j/j! ψ_{k-j,p}
function dressed_plain(vr, κ)
    φ = Dict{Tuple{Int,Int},BigFloat}()
    for k = 0:NA, p = 0:(k÷2)
        φ[(k, p)] = sum(
            big(κ)^j / factorial(big(j)) * big(get(vr, (k - j, p), 0.0)) for
            j = 0:k if haskey(vr, (k - j, p));
            init = big(0),
        )
    end
    φ
end
function trueΨ(i, ρ)
    j = findfirst(==(ρ), refs.ρs)
    ρ <= 3 ? big(fock_sum(v[i], Double64(ρ))) : big(refs.outer[i, j])
end
f1(x) = @sprintf("%8.1e", Float64(x))

function report(i, ρs, κs, cs)
    φa, θ = R.rays[i]
    println(
        "\n## ray $i: φ = $(round(φa; digits = 3)), θ12 = $θ,  s_dir = $(round(kappa1(EREF) * cos(φa) + ZN * sin(φa); digits = 3))",
    )
    println(
        "row                         | ",
        join((@sprintf("ρ=%-6g", ρ) for ρ in ρs), " | "),
    )
    Ψ = [trueΨ(i, ρ) for ρ in ρs]
    L = [log(big(ρ)) for ρ in ρs]
    row(name, f) =
        println(rpad(name, 27), " | ", join((f1(f(j)) for j in eachindex(ρs)), " | "))
    row(
        "plain C",
        j ->
            maximum(
                abs(big(val)) * big(ρs[j])^k * abs(L[j])^p for
                ((k, p), val) in v[i] if k <= NA
            ) / abs(Ψ[j]),
    )
    row(
        "plain error K=80",
        j ->
            abs(
                sum(big(val) * big(ρs[j])^k * L[j]^p for ((k, p), val) in v[i] if k <= NA) -
                Ψ[j],
            ) / abs(Ψ[j]),
    )
    row(
        "sector floor",
        j ->
            maximum(
                abs(L[j])^p * abs(
                    sum(
                        big(val) * big(ρs[j])^k for
                        ((k, q), val) in v[i] if q == p && k <= NA
                    ),
                ) for p = 0:(NA÷2)
            ) / abs(Ψ[j]),
    )
    for κ in κs
        φ = dressed_plain(v[i], κ)
        row(
            "dressed κ=$(round(κ; digits = 3)) C",
            j ->
                maximum(abs(val) * big(ρs[j])^k * abs(L[j])^p for ((k, p), val) in φ) /
                abs(Ψ[j] * exp(big(κ) * ρs[j])),
        )
        row(
            "dressed κ=$(round(κ; digits = 3)) Ck",
            j ->
                maximum(
                    abs(sum(φ[(k, p)] * L[j]^p for p = 0:(k÷2))) * big(ρs[j])^k for k = 0:NA
                ) / abs(Ψ[j] * exp(big(κ) * ρs[j])),
        )
    end
    for c in cs
        S = sectors_x(v[i], c)
        for κ in κs
            e = exp_series(big(κ) * big(c), NA)
            D = [smul(s, e) for s in S]
            tag = "A c=$c κ=$(round(κ; digits = 3))"
            xs = [big(ρ) / (big(ρ) + big(c)) for ρ in ρs]
            Φ = [Ψ[j] * exp(big(κ) * ρs[j]) for j in eachindex(ρs)]
            row(
                tag * " C",
                j ->
                    maximum(
                        abs(D[p+1][n+1]) * xs[j]^n * abs(L[j])^p for p = 0:(NA÷2), n = 0:NA
                    ) / abs(Φ[j]),
            )
            row(
                tag * " Cn",
                j ->
                    maximum(
                        abs(sum(D[p+1][n+1] * L[j]^p for p = 0:(NA÷2))) * xs[j]^n for
                        n = 0:NA
                    ) / abs(Φ[j]),
            )
            row(
                tag * " error N=80",
                j ->
                    abs(
                        sum(D[p+1][n+1] * L[j]^p * xs[j]^n for p = 0:(NA÷2), n = 0:NA) -
                        Φ[j],
                    ) / abs(Φ[j]),
            )
            row(
                tag * " error N=40",
                j ->
                    abs(
                        sum(D[p+1][n+1] * L[j]^p * xs[j]^n for p = 0:(NA÷2), n = 0:40) -
                        Φ[j],
                    ) / abs(Φ[j]),
            )
            κ == κs[end] &&
                c == cs[1] &&
                begin
                    println(
                        "   max_p |d_pn| for n = 10, 20, …, 80 (",
                        tag,
                        "): ",
                        join(
                            (
                                f1(maximum(abs(D[p+1][n+1]) for p = 0:(NA÷2))) for
                                n = 10:10:80
                            ),
                            " ",
                        ),
                    )
                    println(
                        "   sector p = 0, 1, 2: d_pn at n = 20, 40, 60, 80: ",
                        join(
                            (join((f1(D[p+1][n+1]) for n = 20:20:80), " ") for p = 0:2),
                            " ; ",
                        ),
                    )
                end
        end
    end
end
if abspath(PROGRAM_FILE) == @__FILE__()
    ρs = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0]
    for i in (2, 4, 1)
        report(i, ρs, [0.0, kappa1(EREF), sqrt(-2EREF), 4.0], [1.0, 3.0])
    end
end
