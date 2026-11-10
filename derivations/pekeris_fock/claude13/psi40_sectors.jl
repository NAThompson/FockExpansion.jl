# psi40: every sector with a two-centre algebraic source, in closed form (PHASE 14, claude13/NOTES.md).
#
#   julia --project=../../.. psi40_sectors.jl        # checks: 256-bit spectral data, repo psi40 (finite differences in E, a21)
#
# Notation (R = 1): s = sin(alpha), c = cos(alpha), sigma = r1 + r2, xi = r12, v = s cos(theta) = 1 - xi^2, Q = xi sigma,
#   Y40 = 4c^2 - 1, Y42 = (3v^2 - s^2)/2,  L = log(sigma + xi),
#   W = c v U' + 2 xi v V' + s c (pi - 2 alpha),  V' = sqrt(1+v) (asin(v) + pi/2),  U' = Clausen-log atom of psi41_z2.
# L4+ = inverse of Lambda^2 - 32 on the complement of Y40, Y42 (source projected, result without Y4 component).
# All functions are generic in the number type (Float64, BigFloat); alpha is folded to [0, pi/2] (exchange symmetry).
using FockExpansion, Printf
const FE = FockExpansion

function parts13(α, θ)
    α, θ = promote(float(α), float(θ))
    π = FE.typedpi(α)
    (; α, θ, v, ξ, σ, d, opv) = FE.geometry(FE.fold_half(α, π), θ)
    s, c = sincos(α)
    P = sqrt(opv)
    g = ξ * P                                   # cos(beta), beta = asin(v)
    β = atan(v, g)
    U = FE.clausen_logs(α, cos(θ), 2sin(θ / 2)^2, 2cos(θ / 2)^2, β, s, c, g) + π * log((d + ξ)^2 / (g + c))
    W = c * v * U + 2ξ * v * P * (β + π / 2) + s * c * (π - 2α)
    G = oftype(π, Base.MathConstants.catalan)
    χ = FE.chi(α, cos(θ), 2sin(θ / 2)^2, 2cos(θ / 2)^2)
    (; π, G, α, θ, s, c, v, ξ, σ, Q = ξ * σ, L = log(σ + ξ), W, χ, Y40 = 4c^2 - 1, Y42 = (3v^2 - s^2) / 2)
end

# Exact Y4 constants (a_k, b_k) of F_k (PSLQ on 100-digit quadrature values; G = Catalan).
y4const(k, π, G) =
    k == 1 ? (-(3π + 10) / (864π), (-92 - 27π + 144G) / (432π)) :
    k == 2 ? (-(15π + 44) / (864π), (-1053π - 3280 + 5040G) / (10800π)) :
    k == 3 ? ((-58 - 17π + 96G) / (432π), (-44 - 13π + 48G) / (216π)) :
    k == 4 ? ((-360 - 91π + 480G) / (3600π), (120 + 67π + 240G) / (1800π)) :
    k == 5 ? (-(15π + 37) / (10800π), -(15π + 37) / (2700π)) :
    k == 6 ? ((-9π - 22 + 36G) / (108π), (-9π - 22 + 36G) / (27π)) : error("k")

"""F_k = L4+[T_k]:  T1 = sigma/xi, T2 = sigma s/xi, T3 = V1 xi, T4 = V1 xi^3, T5 = sigma xi, T6 = sigma/(xi s) = V0 V1/2."""
function F13(k, p)
    (; π, G, s, v, Q, L, W, Y40, Y42) = p
    a, b = y4const(k, π, G)
    h = a * Y40 + b * Y42
    k == 1 && return h - (π + 1) / (48π) + s * v / 8 - Q * (s + 3v) / 12 - Y42 * L / 6 + W / (12π)
    k == 2 && return h - (7π + 10) / (240π) + 7s * v / 40 - Q * (13s + 21v - 6) / 60 - 7Y42 * L / 30 + W / (6π)
    k == 3 && return h - (π + 1) / (24π) + s * v / 12 - Q * (3s + v - 2) / 6 - (Y40 + Y42) * L / 9 + W / (6π)
    k == 4 && return h - one(π) / 40 + s * v / 20 - Q * (3s - v - 2) / 10 - (Y40 + Y42) * L / 15
    k == 5 && return h - 1 / (240π) - Q / 30 + W / (60π)
    return h - (3π + 4) / (24π) + s * v / 2 - Q * (3s + 3v - 2) / 3 - (Y40 + 4Y42) * L / 6 + 2W / (3π)
end
F13(k, α, θ) = F13(k, parts13(α, θ))

"""L4+ chi = (L4+ h_chi - chi + P4 chi)/20, h_chi = (2/3) T6 - 8(pi-2) v/(3 pi), P4 chi = (3pi-8)/(45pi) (Y40 + 4 Y42)."""
L4chi(p) = (2F13(6, p) / 3 + 2(p.π - 2) * p.v / (15p.π) - p.χ + (3p.π - 8) / (45p.π) * (p.Y40 + 4p.Y42)) / 20

"""Z^1 coefficient of d psi40/dE, as assembled from the F_k and L4+ chi."""
M1_assembled(p) = -(2p.π - 19) * p.v / (225p.π) - (4F13(1, p) + F13(2, p)) / 18 - (6F13(3, p) - F13(4, p)) / 36 - 2F13(5, p) / 3 + 2L4chi(p)
"""The same, collected (simp13.py)."""
function M1(p)
    (; π, G, s, v, Q, L, W, χ, Y40, Y42) = p
    one(π) / 240 + 1 / (180π) + (π + 13) * v / (225π) - s * v / 60 + Q * (7s + 7v + 2) / 180 +
    (Y40 + 4Y42) * (L / 180 + (26π - 11 - 30G) / (2700π)) - W / (45π) - χ / 10
end

"""d psi40/dE (pure), general Z, E, a21."""
function dE_psi40(α, θ; Z, E, a21)
    p = parts13(α, θ)
    (; π, s, v, Y40) = p
    E / 48 - one(π) * 11 / 1152 - (one(π) / 720 + a21 / 10) * v + Z * M1(p) - Z^2 * (s / 18 + 4Y40 / (135π) + one(π) * 11 / 288)
end
"""All E-dependent terms: psi40(E) - psi40(E = 0) = E^2/96 + E * dE_psi40(E = 0)."""
psi40_Epart(α, θ; Z, E, a21) = E^2 / 96 + E * dE_psi40(α, θ; Z, E = zero(E), a21)

"""Pure psi41^(2) = B (5 F4/6 - F3 + F5 - F1), collected; B = (pi-2)/(3pi)."""
function psi41_z2_pure(p)
    (; π, G, s, v, Q, L, W, Y40, Y42) = p
    k = (π - 2) / π
    one(π) / 72 - 1 / (120π) - 7 / (180π^2) - k * s * v / 18 + k * Q * (10s + 15v - 6) / 90 + k * (Y40 + 4Y42) * L / 54 - 7k * W / (90π) +
    k * ((110π + 319 - 600G) * Y40 + 4 * (200π + 619 - 600G) * Y42) / (16200π)
end
"""d psi40/d a21 = -(psi41 without its Y4 part)/(Z B)."""
function da21_psi40(α, θ; Z, E)
    p = parts13(α, θ)
    (; π, s, v, ξ) = p
    B = (π - 2) / (3π)
    z1 = (π - 2) / (2880π) * (3 * (32E - 15) - 8 * (12E - 5) * ξ^2)
    z3 = -(π - 2) / (120π) * (4 + 5s) * v
    -(z1 + Z * psi41_z2_pure(p) + Z^2 * z3) / B
end
"""Z^1 piece L4+[2 V1 psi30^(0)], psi30^(0) = xi (1 + 2v)/72."""
psi40_z1_v1(p) = (3F13(3, p) - 2F13(4, p)) / 36
"""Z^3 piece L4+[-2 V0 psi30^(3)], psi30^(3) = -sigma (2 + 5 s)/36."""
psi40_z3_v0(p) = (2F13(1, p) + 5F13(2, p)) / 18
"""L4+[s v] = -v (2 s + c (pi - 2 alpha))/48 (for 12 psi41^(3))."""
L4sv(p) = -p.v * (2p.s + p.c * (p.π - 2p.α)) / 48
"""Explicit parts of the charge sectors at E = a21 = 0 (pure): psi40 = sum_j Z^j C_j,
C0 = psi40^(0), C4 = psi40^(4) (complete); X1, X3 = closed parts of C1, C3 (the rest is the core, NOTES.md)."""
function explicit_sectors(p)
    (; π, s, v, Y40) = p
    k = (π - 2) / π
    (C0 = one(π) / 1152 + v / 360, C4 = s / 36 + one(π) * 7 / 288 + 2Y40 / (135π),
        X1 = k * (one(π) / 1536 + v / 120) + psi40_z1_v1(p), X3 = k * (v / 50 - L4sv(p) / 2) + psi40_z3_v0(p))
end

if abspath(PROGRAM_FILE) == @__FILE__
    setprecision(BigFloat, 256)
    load(f) = [parse.(BigFloat, split(l)) for l in eachline(joinpath(@__DIR__, f)) if !startswith(l, "#")]
    println("== (1) closed forms incl. exact Y4 constants vs 256-bit spectral L4+ (n = 80), absolute, no fitted parameter")
    rows = load("d80.txt"); P = [parts13(r[1], r[2]) for r in rows]
    names = ["sigma/xi", "sigma s/xi", "V1 xi", "V1 xi^3", "sigma xi", "sigma/(xi s)"]
    for k = 1:6
        @printf("  F%d = L4+[%-12s]  max |closed - spectral| over %d points = %.2e\n", k, names[k], length(rows), maximum(abs(F13(k, p) - r[2+k]) for (p, r) in zip(P, rows)))
    end
    @printf("  L4+[chi]                 max = %.2e\n", maximum(abs(L4chi(p) - r[11]) for (p, r) in zip(P, rows)))
    @printf("  2 L4+[1/s] + 5 L4+[s] + (s + 8 Y40/(15 pi))/4   max = %.2e\n", maximum(abs(2r[9] + 5r[10] + (p.s + 8p.Y40 / (15p.π)) / 4) for (p, r) in zip(P, rows)))
    @printf("  M1 collected vs assembled max = %.2e\n", maximum(abs(M1(p) - M1_assembled(p)) for p in P[1:50]))
    @printf("  psi41_z2_pure collected vs B(5F4/6-F3+F5-F1)  max = %.2e\n",
        maximum(abs(psi41_z2_pure(p) - (p.π - 2) / (3p.π) * (5F13(4, p) / 6 - F13(3, p) + F13(5, p) - F13(1, p))) for p in P[1:50]))
    rows = load("e80.txt")
    @printf("  L4+[s v]                 max = %.2e\n", maximum(abs(L4sv(parts13(r[1], r[2])) - r[3]) for r in rows))
    f = joinpath(@__DIR__, "../claude9/spec40.txt")
    if isfile(f)
        rows = [parse.(BigFloat, split(l)) for l in eachline(f)][1:200]
        e0 = maximum(abs(explicit_sectors(parts13(r[1], r[2])).C0 - r[3]) for r in rows)
        e4 = maximum(abs(explicit_sectors(parts13(r[1], r[2])).C4 - r[7]) for r in rows)
        @printf("  psi40^(0), psi40^(4) vs claude9/spec40.txt (60-digit chain): %.2e  %.2e\n", e0, e4)
    end
    println("== (2) E- and a21-dependent parts vs the repo's numerical psi40 (Float64 quadrature, ~1e-13)")
    for Z in (1.0, 2.0), (a, t) in ((0.7, 1.1), (1.5, 0.3), (2.3, 2.0), (0.2, 2.9))
        a21 = 0.4
        f(E, a21) = FE.psi40(a, t; Z, E, a21)
        p0, pp, pm, pa = f(0.0, a21), f(1.0, a21), f(-1.0, a21), f(1.0, 0.0)
        @printf("  Z=%g (%.1f,%.1f)  E-odd: %.1e  E^2: %.1e  full E-part at E=-2.9037: %.1e  d/da21 (E=1): %.1e\n", Z, a, t,
            (pp - pm) / 2 - dE_psi40(a, t; Z, E = 0.0, a21), (pp + pm) / 2 - p0 - 1 / 96,
            f(-2.9037, a21) - p0 - psi40_Epart(a, t; Z, E = -2.9037, a21), (pp - pa) / a21 - da21_psi40(a, t; Z, E = 1.0))
    end
end
