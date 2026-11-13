# Conformally mapped Fock series: shared pieces.
#
# Two maps of the hyperradius are used, ray by ray (fixed direction Ω = (φ, θ),
# r1 = ρ cos φ ≥ r2 = ρ sin φ, θ = θ12):
#
#  A  x = ρ/(ρ + c), centred at the triple collision. ρ = 0 is a logarithmic branch point,
#     so the series keeps the logarithms: e^{κρ}Ψ = Σ_p L^p Σ_n d_pn x^n, L = log ρ.
#     ρ^k = c^k x^k (1 - x)^{-k}, [x^n] = c^k binom(n - 1, n - k).
#  B  x = (ρ - c)/(ρ + c), centred at the regular point ρ = c. It maps the half plane
#     Re ρ > 0 (the strip |Im log ρ| < π/2) on the unit disk; ρ = 0 goes to x = -1 and
#     ρ = ∞ to x = +1. g = e^{sρ}(1 - x)^γ Ψ = Σ_n b_n x^n is an ordinary Taylor series.
#     ρ/c = (1 + x)/(1 - x), log ρ = log c + log(1 + x) - log(1 - x).
#
# Truncated power series are vectors of coefficients, index n + 1 ↔ x^n.
using DoubleFloats, LinearAlgebra, Serialization, Printf
isdefined(Main, :SGrid) || include(joinpath(@__DIR__, "..", "k4", "fock_spectral.jl"))

const EREF = -2.903724377034120
const A21REF = 0.47674787900
const ZN = 2
kappa1(E) = sqrt(2 * (-ZN^2 / 2 - E))
cachedir() = get(ENV, "FOCK_MATCHING_CACHE", joinpath(tempdir(), "fock_matching"))
datadir() = joinpath(@__DIR__, "data")
singlet_constants(kfree) = [(k, l) for k = 2:2:kfree for l = 0:(k÷2) if iseven(k ÷ 2 - l)]

function smul(a::Vector{T}, b::Vector{T}) where {T}
    N = length(a)
    c = zeros(T, N)
    for i = 1:N
        iszero(a[i]) && continue
        for j = 1:(N+1-i)
            c[i+j-1] += a[i] * b[j]
        end
    end
    c
end
# exp(a x/(1 - x)) = Σ f_n x^n: n f_n = (2(n - 1) + a) f_{n-1} - (n - 2) f_{n-2}
function exp_series(a::T, N) where {T}
    f = zeros(T, N + 1)
    f[1] = 1
    for n = 1:N
        f[n+1] = ((2(n - 1) + a) * f[n] - (n >= 2 ? (n - 2) * f[n-1] : zero(T))) / n
    end
    f
end
# (1 - x)^γ
function pow_series(γ::T, N) where {T}
    f = zeros(T, N + 1)
    f[1] = 1
    for n = 1:N
        f[n+1] = f[n] * (n - 1 - γ) / n
    end
    f
end

# Map B: tab[(k, p)][n + 1] = [x^n] ρ^k log^p ρ with ρ = c(1 + x)/(1 - x).
function mobius_table(c::T, K, N) where {T}
    q = zeros(T, N + 1)               # (1 + x)/(1 - x) = 1 + 2x + 2x² + …
    q[1] = 1
    q[2:end] .= 2
    ll = zeros(T, N + 1)              # log c + 2(x + x³/3 + …)
    ll[1] = log(c)
    for n = 1:2:N
        ll[n+1] = T(2) / n
    end
    tab = Dict{Tuple{Int,Int},Vector{T}}()
    P = zeros(T, N + 1)
    P[1] = 1
    for k = 0:K
        k > 0 && (P = c .* smul(P, q))
        cur = P
        for p = 0:(k÷2)
            tab[(k, p)] = cur
            p < k ÷ 2 && (cur = smul(cur, ll))
        end
    end
    tab
end
# Plain coefficients u_n = [x^n] Ψ on a ray from the field values v[(k, p)].
function mobius_coeffs(v::Dict, tab, N; K = maximum(first, keys(v)))
    T = eltype(first(values(tab)))
    u = zeros(T, N + 1)
    for ((k, p), t) in tab
        k > K && continue
        haskey(v, (k, p)) || continue
        u .+= T(v[(k, p)]) .* t
    end
    u
end
# b = coefficients of e^{sρ}(1 - x)^γ Ψ from u; e^{sρ} = e^{sc} exp(2sc x/(1 - x)).
function dress(u::Vector{T}, c, s, γ = 0) where {T}
    N = length(u) - 1
    b = exp(T(s) * T(c)) .* smul(u, exp_series(2 * T(s) * T(c), N))
    iszero(γ) ? b : smul(b, pow_series(T(γ), N))
end
xofρ(ρ, c) = (ρ - c) / (ρ + c)
# partial sums of Ψ at ρ for every truncation order: Ψ_N = e^{-sρ}(1 - x)^{-γ} Σ_{n ≤ N} b_n x^n
function partial_sums(b::Vector{T}, c, s, γ, ρ) where {T}
    x = xofρ(T(ρ), T(c))
    pre = exp(-T(s) * T(ρ)) * (1 - x)^(-T(γ))
    acc = zero(T)
    out = zeros(T, length(b))
    xn = one(T)
    for n in eachindex(b)
        acc += b[n] * xn
        out[n] = pre * acc
        xn *= x
    end
    out
end

# Field values on rays: vals[i][(k, p)] = ψ_kp(φ_i, θ_i).
function ray_values(g::SGrid{T}, d::Dict, rays) where {T}
    map(rays) do (φ, θ)
        X, Y = xy(T(2φ), T(θ))
        ax = baryrow(g, 2X / T(π))
        ay = baryrow(g, 2(Y - T(π)) / T(π))
        Dict(kp => dot(ax, F * ay) for (kp, F) in d)
    end
end
# plain Fock sum on a ray
function fock_sum(v::Dict, ρ::T; K = maximum(first, keys(v))) where {T}
    L = log(ρ)
    s = zero(T)
    for ((k, p), c) in v
        k > K && continue
        s += T(c) * ρ^k * L^p
    end
    s
end
