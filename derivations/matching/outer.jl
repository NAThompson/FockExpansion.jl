# Outer solution in the He⁺(1s) + e channel, evaluated for the matching.
#
# The recurrence is the one of ../outer/outer_series.jl (`outer(E, K)`, BigFloat), included
# unchanged. In the notation of this directory, r> is the far electron and r< the near one:
#
#   f(r>, r<, θ) = e^{-κ r>} r>^γ Σ_{j=0}^{J} r>^{-j} Σ_{l=0}^{j} g_jl(r<) P_l(cos θ),
#   κ = √(2(-Z²/2 - E)),  γ = (Z-1)/κ - 1,  g_jl = e^{-Z r<} × polynomial,  g_00 = e^{-Z r<}.
#
# The expansion holds for r> → ∞ at fixed r<. The exchange-symmetric function used on the
# shell is Ψ_out(r1, r2, θ) = f(max(r1, r2), min(r1, r2), θ): the asymptotic expansion of the
# exact Ψ for r1 → ∞ consists of f(r1, r2) alone, and adding f(r2, r1) there would add a term
# that is singular at r2 → 0 (r2^{γ-j}). `sym = :sum` gives that naive sum for comparison.
include(joinpath(@__DIR__, "..", "outer", "outer_series.jl"))

legendre(l, x) =
    l == 0 ? one(x) :
    l == 1 ? x : ((2l - 1) * x * legendre(l - 1, x) - (l - 1) * legendre(l - 2, x)) / l

# f(r>, r<, θ) truncated after order J, from o = outer(E, K), K ≥ J.
function fouter(o, R, r, θ, J)
    c = cos(θ)
    s = zero(R)
    for j = 0:J, l = 0:j
        haskey(o.g, (j, l)) || continue
        s += R^(-j) * evalg(o.g[(j, l)], r) * legendre(l, c)
    end
    exp(-o.κ * R) * R^(o.σ - 1) * s
end

# Ψ_out at hyperspherical (ρ, α, θ): r1 = ρ cos(α/2), r2 = ρ sin(α/2).
function Ψouter(o, ρ, α, θ, J; sym = :max)
    r1, r2 = ρ * cos(α / 2), ρ * sin(α / 2)
    sym == :sum && return fouter(o, r1, r2, θ, J) + fouter(o, r2, r1, θ, J)
    fouter(o, max(r1, r2), min(r1, r2), θ, J)
end

# value and ρ-derivative (central difference in BigFloat)
function Ψouter_dρ(o, ρ, α, θ, J; sym = :max, h = big(10)^-25)
    v = Ψouter(o, ρ, α, θ, J; sym)
    d = (Ψouter(o, ρ + h, α, θ, J; sym) - Ψouter(o, ρ - h, α, θ, J; sym)) / (2h)
    v, d
end

# Local energy residual (H - E)f / f of the truncated series at (r>, r<, θ), by central
# differences. For L = 0:
#   ∇₁² + ∇₂² = Σ_i (∂²_i + (2/r_i)∂_i) + (1/r1² + 1/r2²)(∂²_θ + cot θ ∂_θ).
function outer_residual(o, E, R, r, θ, J; h = big(10)^-30)
    f(a, b, c) = fouter(o, a, b, c, J)
    f0 = f(R, r, θ)
    d2(g, x) = (g(x + h) - 2g(x) + g(x - h)) / h^2
    d1(g, x) = (g(x + h) - g(x - h)) / (2h)
    lap =
        d2(x -> f(x, r, θ), R) +
        2 / R * d1(x -> f(x, r, θ), R) +
        d2(x -> f(R, x, θ), r) +
        2 / r * d1(x -> f(R, x, θ), r) +
        (1 / r^2 + 1 / R^2) * (d2(x -> f(R, r, x), θ) + cot(θ) * d1(x -> f(R, r, x), θ))
    r12 = sqrt(r^2 + R^2 - 2r * R * cos(θ))
    (-lap / 2 + (-Z / r - Z / R + 1 / r12 - E) * f0) / f0
end
