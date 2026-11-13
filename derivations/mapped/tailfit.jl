# What the coefficients b_n of the decay-fitted solution look like at large n, node by node.
#
# g = e^{sρ}(1 - x)^γ Ψ with the 1s-channel exponent s = κ₁ cos φ + Z sin φ. A component of Ψ
# that decays with another exponent s + Δ appears in g as e^{-Δρ}, bounded in Re ρ > 0 but
# oscillating on the imaginary axis; its coefficients are of Laguerre type,
#   [x^n] e^{-Δρ}(1 - x)^μ ~ n^{-μ/2 - 3/4} cos(2√(2cΔn) + phase),
# so the frequency in √n measures Δ. For every node the window n1:n2 of b_n is fitted by
#   A₀ m_n(Δ, 0) + A₁ m_n(Δ, 1) + B o_n,     o_n = [x^n](1 + x)² log(1 + x) (the ρ² log ρ of ρ = 0)
# on a grid of Δ; reported is the Δ of the smallest residual, against
#   exchange       (Z - κ₁)(cos φ - sin φ)          [e^{-κ₁ r< - Z r>}]
#   closed n = 2   (κ₂ - κ₁) cos φ - (Z/2) sin φ    [e^{-κ₂ r> - Z r</2}]
# usage: julia -t 8 --project=../matching tailfit.jl stage ic n1 n2 fit1 fit2 > out_tailfit.txt
include("decay.jl")

function node_coeffs(d, r, ic; K = maximum(d.Ks), γ = GAMMA)
    T = Double64
    ℓ = lagrange3(T.(d.Es), r.E)
    av = vcat(one(T), r.sol.a)
    c = d.cs[ic]
    map(eachindex(d.φ)) do i
        u = zeros(T, d.N + 1)
        for j in eachindex(ℓ)
            u .+= ℓ[j] .* (view(d.U[(j, K, ic)], i, :, r.cols) * av)
        end
        dress(u, c, sdir(d.φ[i]), γ)
    end
end
model(Δ, μ, c, N) =
    exp(-Δ * c) .* smul(exp_series(-2 * Δ * c, N), pow_series(Float64(μ), N))
function origin_tail(N)
    o = zeros(N + 1)
    for n = 3:N
        o[n+1] = 2 * (-1)^(n + 1) / (n * (n - 1) * (n - 2))
    end
    o
end
function scan(b, c, win; Δs = 0.02:0.02:2.2)
    N = maximum(win)
    y = Float64.(b[win .+ 1])
    o = origin_tail(N)[win .+ 1]
    best = (Inf, NaN)
    res0 = norm(y - o * (o \ y)) / norm(y)
    for Δ in Δs
        A = hcat(model(Δ, 0, c, N)[win .+ 1], model(Δ, 1, c, N)[win .+ 1], o)
        r = norm(y - A * (A \ y)) / norm(y)
        r < best[1] && (best = (r, Δ))
    end
    (; Δ = best[2], res = best[1], res0, rms = norm(y) / sqrt(length(y)))
end

if abspath(PROGRAM_FILE) == @__FILE__()
    stage = ARGS[1]
    ic = parse(Int, ARGS[2])
    win = parse(Int, ARGS[3]):parse(Int, ARGS[4])
    fwin = parse(Int, ARGS[5]):parse(Int, ARGS[6])
    d = loadstage(stage)
    r = decay_fit(d; ic, s = :dir, γ = GAMMA, win = fwin)
    c = d.cs[ic]
    κ1, κ2 = kappa1(EC), sqrt(2 * (-ZN^2 / 8 - EC))
    @printf(
        "stage %s, c = %g, constants from the decay fit on n = %d:%d (E* - E_ref = %+.2e); tail window %d:%d\n",
        stage,
        c,
        first(fwin),
        last(fwin),
        Float64(r.E - EREF),
        first(win),
        last(win)
    )
    b = node_coeffs(d, r, ic)
    println(
        "  φ      θ12    rms b_n   res(no exp)  res(best)   Δ_fit   Δ exchange  Δ closed n=2",
    )
    rows = []
    for i in sortperm(d.φ)
        s = scan(b[i], c, win)
        push!(
            rows,
            (
                d.φ[i],
                d.θ[i],
                s.rms,
                s.res0,
                s.res,
                s.Δ,
                (ZN - κ1) * (cos(d.φ[i]) - sin(d.φ[i])),
                (κ2 - κ1) * cos(d.φ[i]) - ZN / 2 * sin(d.φ[i]),
            ),
        )
    end
    for q in rows[1:6:end]
        @printf("%6.3f  %5.2f   %.2e   %.2e    %.2e    %5.2f    %5.2f     %5.2f\n", q...)
    end
    good = [q for q in rows if q[5] < 0.1 && q[1] < 0.7]
    @printf(
        "nodes with φ < 0.7 and residual < 0.1: %d of %d;  rms(Δ_fit - Δ_exchange) = %.3f, rms(Δ_fit - Δ_closed) = %.3f\n",
        length(good),
        count(q -> q[1] < 0.7, rows),
        sqrt(sum((q[6] - q[7])^2 for q in good) / length(good)),
        sqrt(sum((q[6] - q[8])^2 for q in good) / length(good))
    )
    open(joinpath(datadir(), "tailfit_$(stage)_c$(c).csv"), "w") do io
        println(io, "phi,theta,rms,res0,res,delta,delta_exchange,delta_closed2")
        foreach(q -> println(io, join(q, ",")), rows)
    end
    open(joinpath(datadir(), "nodecoeffs_$(stage)_c$(c).csv"), "w") do io
        println(io, "phi,theta," * join(("b$n" for n = 0:d.N), ","))
        for i in sortperm(d.φ)
            println(io, d.φ[i], ",", d.θ[i], ",", join(Float64.(b[i]), ","))
        end
    end
end
