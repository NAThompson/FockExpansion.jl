# Variational comparison functions for the ground state and their local energy.
#
# The functions are those of ../radius/hylleraas.jl: ψ = Σ c s^l t^{2m} u^n e^{-ζs},
# s = r1 + r2, t = r1 - r2, u = r12, l + 2m + n ≤ Ω, with the two exponents ζ = 1.6 and 6.0 of
# the reference function used in ../matching (Ω = 12, N = 504); smaller Ω give the cheaper
# members. No logarithmic terms, no exponent optimisation.
#
# Local energy, analytic, term by term in BigFloat. With ∂1 = ∂s + ∂t, ∂2 = ∂s - ∂t, ∂12 = ∂u,
#   Tψ = -½[ψ11 + (2/r1)ψ1 + ψ22 + (2/r2)ψ2 + 2ψuu + (4/u)ψu
#           + (r1² - r2² + u²)/(r1 u) ψ1u + (r2² - r1² + u²)/(r2 u) ψ2u].
using Serialization, Printf, LinearAlgebra
include(joinpath(@__DIR__, "..", "radius", "hylleraas.jl"))
setprecision(BigFloat, 320)
hylcache() = get(ENV, "FOCK_MATCHING_CACHE", joinpath(tempdir(), "fock_matching"))
const EREF1 = big"-2.903724377034119598311159245194404446696905"
function hyl_fn(Ω; ζs = (1.6, 6.0))
    file = joinpath(
        hylcache(),
        ζs == (1.6, 6.0) ? "hylleraas_$Ω.jls" : "hylleraas_$(Ω)_$(join(ζs, "_")).jls",
    )
    isfile(file) && return deserialize(file)
    h = hylleraas(Ω, ζs)
    serialize(file, h)
    h
end

# ψ, ∂ρψ-free quantities: value and local energy at (r1, r2, r12).
function hyl_point(h, r1, r2, u; Z = 2)
    r1, r2, u = big(r1), big(r2), big(u)
    s = r1 + r2
    t = r1 - r2
    Ω = maximum(i -> i[1] + 2i[2] + i[3], h.idx)
    ps = [s^j for j = 0:Ω]
    pt = [t^j for j = 0:Ω]
    pu = [u^j for j = 0:Ω]
    ex = [exp(-ζ * s) for ζ in h.ζs]
    pw(p, e) = e < 0 ? zero(s) : p[e+1]
    f = fs = ft = fu = fss = fst = ftt = fuu = fsu = ftu = zero(s)
    for (c, (l, m, n, z)) in zip(h.c, h.idx)
        ζ = h.ζs[z]
        b = 2m
        e = c * ex[z]
        S0 = pw(ps, l)
        S1 = l * pw(ps, l - 1) - ζ * S0
        S2 = l * (l - 1) * pw(ps, l - 2) - 2ζ * l * pw(ps, l - 1) + ζ^2 * S0
        T0 = pw(pt, b)
        T1 = b * pw(pt, b - 1)
        T2 = b * (b - 1) * pw(pt, b - 2)
        U0 = pw(pu, n)
        U1 = n * pw(pu, n - 1)
        U2 = n * (n - 1) * pw(pu, n - 2)
        f += e * S0 * T0 * U0
        fs += e * S1 * T0 * U0
        ft += e * S0 * T1 * U0
        fu += e * S0 * T0 * U1
        fss += e * S2 * T0 * U0
        fst += e * S1 * T1 * U0
        ftt += e * S0 * T2 * U0
        fuu += e * S0 * T0 * U2
        fsu += e * S1 * T0 * U1
        ftu += e * S0 * T1 * U1
    end
    f1, f2 = fs + ft, fs - ft
    f11, f22 = fss + 2fst + ftt, fss - 2fst + ftt
    f1u, f2u = fsu + ftu, fsu - ftu
    Tψ =
        -(
            f11 +
            2 / r1 * f1 +
            f22 +
            2 / r2 * f2 +
            2fuu +
            4 / u * fu +
            (r1^2 - r2^2 + u^2) / (r1 * u) * f1u +
            (r2^2 - r1^2 + u^2) / (r2 * u) * f2u
        ) / 2
    (; Ψ = f, eloc = Tψ / f - Z / r1 - Z / r2 + 1 / u)
end
# at (ρ, φ, θ): r1 = ρ cos φ, r2 = ρ sin φ; r12 formed without cancellation
function hyl_polar(h, ρ, φ, θ)
    ρ, φ, θ = big(ρ), big(φ), big(θ)
    r1, r2 = ρ * cos(φ), ρ * sin(φ)
    u = sqrt((r1 - r2)^2 + 4r1 * r2 * sin(θ / 2)^2)
    hyl_point(h, r1, r2, u)
end

if abspath(PROGRAM_FILE) == @__FILE__()
    # energies, and the analytic local energy against finite differences (two steps)
    function eloc_fd(h, r1, r2, θ, d)
        r1, r2, θ, d = big(r1), big(r2), big(θ), big(d)
        ψ(a, b, c) = hyl_eval(h, a, b, cos(c))
        f0 = ψ(r1, r2, θ)
        d1(a, b, c) = (ψ(r1 + a, r2 + b, θ + c) - ψ(r1 - a, r2 - b, θ - c)) / (2d)
        d2(a, b, c) = (ψ(r1 + a, r2 + b, θ + c) - 2 * f0 + ψ(r1 - a, r2 - b, θ - c)) / d^2
        z = zero(d)
        lap =
            d2(d, z, z) +
            2 / r1 * d1(d, z, z) +
            d2(z, d, z) +
            2 / r2 * d1(z, d, z) +
            (1 / r1^2 + 1 / r2^2) * (d2(z, z, d) + cot(θ) * d1(z, z, d))
        -lap / (2 * f0) - 2 / r1 - 2 / r2 + 1 / sqrt(r1^2 + r2^2 - 2r1 * r2 * cos(θ))
    end
    for Ω in parse.(Int, split(ARGS[1], ","))
        t = @elapsed h = hyl_fn(Ω)
        @printf(
            "Ω=%2d N=%4d  E = %.15f  E - Eref = %+.3e  (%.0f s)\n",
            Ω,
            length(h.idx),
            h.E,
            h.E - EREF1,
            t
        )
        for (r1, r2, θ) in ((0.5, 0.3, 1.0), (0.1, 0.1, 0.2), (3.0, 0.2, 2.5))
            u = sqrt(big(r1)^2 + big(r2)^2 - 2 * big(r1) * big(r2) * cos(big(θ)))
            a = hyl_point(h, r1, r2, u).eloc
            @printf(
                "    (%.1f, %.1f, %.1f)  Eloc - E: analytic %+.8e   FD 1e-20 %+.8e  FD 1e-25 %+.8e\n",
                r1,
                r2,
                θ,
                a - h.E,
                eloc_fd(h, r1, r2, θ, 1e-20) - h.E,
                eloc_fd(h, r1, r2, θ, 1e-25) - h.E
            )
        end
        flush(stdout)
    end
end
