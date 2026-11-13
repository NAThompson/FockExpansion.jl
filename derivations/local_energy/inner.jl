# Inner (Fock) function Ψ = Σ_{k ≤ K} ρ^k L^p ψ_kp(α, θ), L = log ρ, with all its angular
# fields kept, and its local energy.
#
# The fields come from one run of `sfock` (../k4/fock_spectral.jl) at the matched energy with
# all constants a_kl set (the family is affine in them, so this is Φ₀ + Σ a_kl Φ_kl).
# Coordinates: r1 = ρ cos(α/2), r2 = ρ sin(α/2), θ = θ12, and
#   H = -½(∂ρ² + (5/ρ)∂ρ - Λ²/ρ²) + v(α, θ)/ρ,
#   v = 1/(√2 sin(β/2)) - Z(1/cos(α/2) + 1/sin(α/2)),  cos β = sin α cos θ.
# ρ-derivatives are analytic: (∂ρ² + (5/ρ)∂ρ) ρ^k L^p
#   = ρ^{k-2}(k(k+4)L^p + 2(k+2)p L^{p-1} + p(p-1)L^{p-2}).
# The local energy is formed in two ways:
#   :spec  by differentiating the fields on their own grid. On the (X, Y) = (α - β, α + β)
#          grid w Λ² = -16 (∂_X cos X ∂_X - ∂_Y cos Y ∂_Y), w = cos X - cos Y = 2 sin α sin β,
#          with the differentiation matrix of the polynomial interpolant through the n
#          Gauss-Legendre nodes (the interpolant that `interp` evaluates). wΛ²ψ_kp is smooth
#          and is interpolated to the point; Λ²ψ_kp itself has the Coulomb singularities and
#          is not (interpolating it gave a spurious 1e-4). This is the local energy of the
#          function as represented.
#   :rec   from the recurrence the fields were solved from,
#          Λ²ψ_kp = k(k+4)ψ_kp + 2(k+2)(p+1)ψ_k,p+1 + (p+1)(p+2)ψ_k,p+2 + 2Eψ_k-2,p - 2vψ_k-1,p,
#          which leaves exactly two orders,
#          (H - E)Ψ_K = Σ_p L^p [ρ^{K-1}(v ψ_K,p - E ψ_K-1,p) - E ρ^K ψ_K,p]: truncation alone.
# The difference of the two is the discretisation error of the angular solves.
using DoubleFloats, LinearAlgebra, Serialization, Printf
isdefined(Main, :SGrid) || include(joinpath(@__DIR__, "..", "k4", "fock_spectral.jl"))
lecache() = get(ENV, "FOCK_MATCHING_CACHE", joinpath(tempdir(), "fock_matching"))

struct InnerFn{T}
    g::SGrid{T}
    E::T
    K::Int
    kp::Vector{Tuple{Int,Int}}
    ψ::Array{T,3}
    WΛ::Array{T,3}             # w Λ²ψ_kp on the grid
    idx::Dict{Tuple{Int,Int},Int}
end

# Differentiation matrix d/dx of the interpolant through the nodes g.x.
function diffmatrix(g::SGrid{T}) where {T}
    n = g.n
    D = zeros(T, n, n)
    for i = 1:n
        for j = 1:n
            i == j && continue
            D[i, j] = (g.bw[j] / g.bw[i]) / (g.x[i] - g.x[j])
        end
        D[i, i] = -sum(D[i, j] for j = 1:n if j != i)
    end
    D .* (2 / T(π))
end
# w Λ² of a grid function, spectrally.
function wlambda2(g::SGrid{T}, D, Dt, ψ) where {T}
    a = D * (g.cosX .* (D * ψ))
    b = ((ψ * Dt) .* g.cosX') * Dt
    -16 .* (a .+ b)
end
function InnerFn(g::SGrid{T}, E, ψd::Dict) where {T}
    kp = sort(collect(keys(ψd)))
    K = maximum(first, kp)
    n = g.n
    ψ = zeros(T, n, n, length(kp))
    WΛ = similar(ψ)
    D = diffmatrix(g)
    Dt = permutedims(D)
    Threads.@threads for i in eachindex(kp)
        ψ[:, :, i] = ψd[kp[i]]
        WΛ[:, :, i] = wlambda2(g, D, Dt, ψd[kp[i]])
    end
    InnerFn{T}(g, T(E), K, kp, ψ, WΛ, Dict(q => i for (i, q) in enumerate(kp)))
end

# Run (or load) the chain. `a`: Dict (k, l) => constant.
function inner_fn(tag, E, a; n = 128, kmax = 70, T = Double64)
    file = joinpath(lecache(), "le_inner_$(tag)_n$(n)_K$(kmax).jls")
    g = SGrid(T, n)
    if isfile(file)
        d = deserialize(file)
    else
        t0 = time()
        free = Dict{Tuple{Int,Int},Any}(k => T(v) for (k, v) in a)
        d = sfock(g; Z = 2, E = T(E), kmax, free)
        serialize(file, d)
        @printf("chain %s n=%d K=%d: %.0f s\n", tag, n, kmax, time() - t0)
    end
    InnerFn(g, E, d)
end

# Values of all fields at one direction (α, θ): ψ_kp and Λ²ψ_kp (spectral).
function angle_coeffs(f::InnerFn{T}, α, θ) where {T}
    α, θ = T(α), T(θ)
    X, Y = xy(α, θ)
    ax = baryrow(f.g, 2X / T(π))
    ay = baryrow(f.g, 2(Y - T(π)) / T(π))
    n = f.g.n
    m = length(f.kp)
    con(A) = (permutedims(reshape(permutedims(ax) * reshape(A, n, n * m), n, m)) * ay)
    omv, opv = cosbeta_parts(α, θ)
    w = 2sin(α) * sqrt(omv * opv)
    (; v = con(f.ψ), ls = con(f.WΛ) ./ w, α, θ, vp = vpot(α, θ))
end
# 1 ∓ cos β = 1 ∓ sin α cos θ without cancellation; 1 - cos β = (r12/ρ)².
function cosbeta_parts(α::T, θ::T) where {T}
    s = sin(α)
    q = sin(T(π) / 4 - α / 2)
    2q^2 + 2s * sin(θ / 2)^2, 2q^2 + 2s * cos(θ / 2)^2
end
# v(α, θ) = ρ V
vpot(α::T, θ::T; Z = 2) where {T} =
    1 / sqrt(cosbeta_parts(α, θ)[1]) - Z * (1 / cos(α / 2) + 1 / sin(α / 2))

# Ψ, ∂ρΨ and (HΨ - EΨ)/Ψ at radius ρ along the direction of `c`, truncated at K.
function inner_point(f::InnerFn{T}, c, ρ; K = f.K, mode = :spec) where {T}
    ρ = T(ρ)
    L = log(ρ)
    E = f.E
    Ψ = zero(T)
    dΨ = zero(T)
    S = zero(T)
    for (i, (k, p)) in enumerate(f.kp)
        k > K && continue
        Lp = L^p
        Lp1 = p >= 1 ? L^(p - 1) : zero(T)
        Lp2 = p >= 2 ? L^(p - 2) : zero(T)
        ρk2 = ρ^(k - 2)
        Ψ += ρk2 * ρ^2 * Lp * c.v[i]
        dΨ += ρk2 * ρ * (k * Lp + p * Lp1) * c.v[i]
        if mode == :spec
            S +=
                ρk2 * (
                    (k * (k + 4) * Lp + 2(k + 2) * p * Lp1 + p * (p - 1) * Lp2) * c.v[i] -
                    Lp * c.ls[i]
                )
        elseif k == K
            S += -2 * ρk2 * ρ * Lp * (c.vp * c.v[i] - E * ρ * c.v[i])
        elseif k == K - 1
            S += 2 * ρk2 * ρ^2 * Lp * E * c.v[i]
        end
    end
    res = mode == :spec ? -S / 2 + (c.vp / ρ - E) * Ψ : -S / 2
    (; Ψ, dΨ, eloc = res / Ψ)
end
