# Closed forms of F_k = L4+[T_k] (pure inverse of Lambda^2 - 32) for the two-centre algebraic sources
#   T1 = sigma/xi, T2 = sigma*s/xi, T3 = V1*xi, T4 = V1*xi^3, T5 = sigma*xi, T6 = sigma/(xi*s) = V0*V1/2
# (R = 1, s = sin(alpha), sigma = r1 + r2, xi = r12, v = s*cos(theta) = 1 - xi^2, V1 = 1/r1 + 1/r2 = 2 sigma/s).
# Each is  A + B*L + C*W + a*Y40 + b*Y42  with L = log(sigma + xi) and the single weight-2 combination
#   W = cos(alpha) v U' + 2 xi v V' + s cos(alpha) (pi - 2 alpha),   V' = sqrt(1+v) (asin(v) + pi/2),
# U' the Clausen-log atom of psi41_z2 (src/fourth_order.jl). Generic in the number type; alpha is folded to [0, pi/2].
using FockExpansion
const FE = FockExpansion
# (a_k, b_k): Y40, Y42 coefficients that make F_k orthogonal to the k = 4 harmonics (const13.jl, numerical).
const Y4C = Dict{Int,NTuple{2,BigFloat}}()
function load_y4c(file = joinpath(@__DIR__, "y4const.txt"))
    isfile(file) || return
    for l in eachline(file)
        t = split(l)
        Y4C[parse(Int, t[1])] = (parse(BigFloat, t[2]), parse(BigFloat, t[3]))
    end
end
function parts13(α, θ)
    α, θ = promote(float(α), float(θ))
    π = FE.typedpi(α)
    (; α, θ, v, ξ, σ, d, opv) = FE.geometry(FE.fold_half(α, π), θ)
    s, c = sincos(α)
    P = sqrt(opv)
    G = ξ * P
    β = atan(v, G)
    U = FE.clausen_logs(α, cos(θ), 2sin(θ / 2)^2, 2cos(θ / 2)^2, β, s, c, G) + π * log((d + ξ)^2 / (G + c))
    W = c * v * U + 2ξ * v * P * (β + π / 2) + s * c * (π - 2α)
    (; π, s, c, v, ξ, σ, L = log(σ + ξ), W, Y40 = 4c^2 - 1, Y42 = (3v^2 - s^2) / 2)
end
# F_k without the harmonic constants
function F13_raw(k, p)
    (; π, s, v, ξ, σ, L, W, Y40, Y42) = p
    k == 1 && return -(π + 1) / (48π) - (ξ * σ * (12 + 4s - 12ξ^2) - 6s * v) / 48 - Y42 * L / 6 + W / (12π)
    k == 2 && return -(7π + 10) / (240π) - (ξ * σ * (60 + 52s - 84ξ^2) - 42s * v) / 240 - 7Y42 * L / 30 + W / (6π)
    k == 3 && return -(π + 1) / (24π) - (ξ * σ * (-4 + 12s - 4ξ^2) - 2s * v) / 24 - (Y40 + Y42) * L / 9 + W / (6π)
    k == 4 && return -one(π) / 40 - (ξ * σ * (-12 + 12s + 4ξ^2) - 2s * v) / 40 - (Y40 + Y42) * L / 15
    k == 5 && return -1 / (240π) - ξ * σ / 30 + W / (60π)
    k == 6 && return -(3π + 4) / (24π) - (ξ * σ * (8 + 24s - 24ξ^2) - 12s * v) / 24 - (Y40 + 4Y42) * L / 6 + 2W / (3π)
    error("k")
end
F13_raw(k, α, θ) = F13_raw(k, parts13(α, θ))
function F13(k, p)
    a, b = Y4C[k]
    F13_raw(k, p) + oftype(p.π, a) * p.Y40 + oftype(p.π, b) * p.Y42
end
F13(k, α, θ) = F13(k, parts13(α, θ))
