# Numbers for the figure → data/fig_*.csv
# usage: julia --project=../matching figdata.jl fitname(c=0.5) fitname(c=1)
include("origin.jl")
include("series.jl")
const IR = 2                       # ray φ = 0.3, θ12 = 1.1
csv(name, header, rows) = open(joinpath(datadir(), name), "w") do io
    println(io, header)
    foreach(r -> println(io, join((@sprintf("%.6e", Float64(x)) for x in r), ",")), rows)
end
function figdata(fit05, fit1)
    setprecision(BigFloat, 400)
    φ, θ = Rm.rays[IR]
    s = sdir(φ)
    vm = Rm.vals[("s1_L40", 128, 80)][IR]
    F05 = deserialize(joinpath(datadir(), "rays_fit_$fit05.jls")).vals[IR]
    F1 = deserialize(joinpath(datadir(), "rays_fit_$fit1.jls")).vals[IR]
    hs = hylscale(Rm.vals[("s1_L40", 128, 80)])[1]
    ρs = refs.ρs
    Ψ = [
        ρ <= 3 ? big(fock_sum(F1, Double64(ρ))) : big(refs.outer[IR, j]) for
        (j, ρ) in enumerate(ρs)
    ]
    L = [log(big(ρ)) for ρ in ρs]
    κ = sqrt(-2EREF)
    # cancellation and errors
    φd = dressed_plain(vm, κ)
    S1 = sectors_x(vm, 1.0)
    D1 = [smul(q, exp_series(big(κ) * 1, NA)) for q in S1]
    S3 = sectors_x(vm, 3.0)
    bm05 = coeffs(vm, 0.5, φ)
    bf05 = coeffs(F05, 0.5, φ)
    bm1 = coeffs(vm, 1.0, φ)
    bf1 = coeffs(F1, 1.0, φ)
    rows = []
    for (j, ρ) in enumerate(ρs)
        r = big(ρ)
        Φ = Ψ[j] * exp(big(κ) * r)
        x1, x3 = r / (r + 1), r / (r + 3)
        plainC =
            maximum(abs(big(val)) * r^k * abs(L[j])^p for ((k, p), val) in vm) / abs(Ψ[j])
        plainE = abs(sum(big(val) * r^k * L[j]^p for ((k, p), val) in vm) / Ψ[j] - 1)
        floorC =
            maximum(
                abs(L[j])^p * abs(sum(big(val) * r^k for ((k, q), val) in vm if q == p)) for
                p = 0:(NA÷2)
            ) / abs(Ψ[j])
        dresC = maximum(abs(val) * r^k * abs(L[j])^p for ((k, p), val) in φd) / abs(Φ)
        AC =
            maximum(abs(D1[p+1][n+1]) * x1^n * abs(L[j])^p for p = 0:(NA÷2), n = 0:NA) /
            abs(Φ)
        AE1 = abs(sum(D1[p+1][n+1] * L[j]^p * x1^n for p = 0:(NA÷2), n = 0:NA) / Φ - 1)
        AE3 = abs(sum(S3[p+1][n+1] * L[j]^p * x3^n for p = 0:(NA÷2), n = 0:NA) / Ψ[j] - 1)
        xb = xofρ(r, big(0.5))
        BC =
            maximum(abs(bf05[n+1]) * xb^n for n = 0:80) /
            abs(sum(bf05[n+1] * xb^n for n = 0:80))
        Bm05 = abs(partial_sums(bm05, 0.5, s, GAMMA, ρ)[51] / Ψ[j] - 1)
        Bf05 = abs(partial_sums(bf05, 0.5, s, GAMMA, ρ)[81] / Ψ[j] - 1)
        Bm1 = abs(partial_sums(bm1, 1.0, s, GAMMA, ρ)[26] / Ψ[j] - 1)
        Bf1 = abs(partial_sums(bf1, 1.0, s, GAMMA, ρ)[41] / Ψ[j] - 1)
        self = abs(
            partial_sums(bf05, 0.5, s, GAMMA, ρ)[81] /
            partial_sums(bf1, 1.0, s, GAMMA, ρ)[41] - 1,
        )
        refunc =
            ρ < 3 ? abs(big(fock_sum(F1, Double64(ρ))) / (hs * refs.hyl[IR, j]) - 1) :
            abs(refs.outer[IR, j] / (hs * refs.hyl[IR, j]) - 1)
        push!(
            rows,
            (
                ρ,
                plainC,
                plainE,
                floorC,
                dresC,
                AC,
                AE1,
                AE3,
                BC,
                Bm05,
                Bf05,
                Bm1,
                Bf1,
                refunc,
                self,
            ),
        )
    end
    csv(
        "fig_rho.csv",
        "rho,plainC,plainE,floorC,dresC,AC,AE1,AE3,BC,Bm05,Bf05,Bm1,Bf1,refunc,self",
        rows,
    )
    # coefficients; one unphysical regular solution for comparison: the response to a21 at
    # the node nearest to the ray
    d = loadstage("st4")
    i = argmin([(d.φ[q] - φ)^2 + (d.θ[q] - θ)^2 for q in eachindex(d.φ)])
    resp = dress(d.U[(1, maximum(d.Ks), 2)][i, :, 2], 1.0, sdir(d.φ[i]), GAMMA)
    rows = [
        (
            n,
            abs(bm05[n+1]),
            abs(bf05[n+1]),
            abs(bm1[n+1]),
            abs(bf1[n+1]),
            maximum(abs(D1[p+1][n+1]) for p = 0:(NA÷2)),
            abs(D1[1][n+1]),
            abs(D1[2][n+1]),
            abs(resp[n+1]),
        ) for n = 0:NB
    ]
    csv("fig_coef.csv", "n,bm05,bf05,bm1,bf1,Amax,A0,A1,resp", rows)
end
abspath(PROGRAM_FILE) == @__FILE__() && figdata(ARGS[1], ARGS[2])
