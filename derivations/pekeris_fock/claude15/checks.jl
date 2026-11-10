# Small identity checks behind NOTES.md.   usage: julia --project=../../.. checks.jl
include("closed_density.jl")
using QuadGK, Random
Random.seed!(1)
# (1) asin form of the panel kernel and the linear forms: Ahat/sqrt(P) = (2/pi) int_0^1 du [(1-u^2) E^2 + u^2 lam^2]^(-1/2),
#     E^2 = P + lam^2 = (1+t^2)^2 (1 - m.x), lam^2 = 4 y^2 t^2 = 2 t^2 (1 - a.x)
let worst = 0.0
    for _ = 1:200
        x1, x2 = (r = sqrt(rand()); φ = 2π * rand(); (r * cos(φ), r * sin(φ))); t = rand(); p = rand(PANELS)
        b, y2 = by2(p, x1, x2); (a, nh) = geom(p)
        P = 1 + b + (2 - 4y2) * t^2 + (1 - b) * t^4; lam2 = 4y2 * t^2
        κ = (1 - t^2) / (1 + t^2)
        E2 = (1 + t^2)^2 * (1 - κ * (nh[1] * x1 + nh[2] * x2)); la = 2t^2 * (1 - a[1] * x1 - a[2] * x2)
        lhs = (2 / π) * atan(sqrt(P) / sqrt(lam2)) / sqrt(P)
        rhs = (2 / π) * quadgk(u -> 1 / sqrt((1 - u^2) * E2 + u^2 * lam2), 0, 1; rtol = 1e-13)[1]
        worst = max(worst, abs(E2 - P - lam2), abs(la - lam2), abs(lhs / rhs - 1))
    end
    @printf("(1) linear forms and asin form, 200 random (panel, x, t): max deviation %.1e\n", worst)
end
# (2) case A: W = sqrt2 t / ((A+ + B+ T) sqrt((A- - B- T)(A+ - B+ T))) against the barycentric weight of density.jl
let worst = 0.0
    for (s1, s2) in ((0.3, 0.4), (0.7, 0.2), (0.1, 0.8)), sg in (1, -1)
        μ = sg * s2; ν = (1 - s2) * s1
        Am, Bm, Ap, Bp = 1 - μ - ν, 1 - μ + ν, 1 + μ - ν, 1 + μ + ν
        t1 = sqrt(min(Am / Bm, Ap / Bp))
        Ab, Bb, Ao, Bo = sg == 1 ? (Am, Bm, Ap, Bp) : (Ap, Bp, Am, Bm)       # binding factor first; t = t1 sin(phi) removes its root
        f(k) = quadgk(φ -> (t = t1 * sin(φ); sqrt(2) * log((1 + t) / (1 - t)) * t^(k + 1) * t1 / ((Ap + Bp * t^2) * sqrt(Ab * (Ao - Bo * t^2)))), 0, π / 2; rtol = 1e-13)[1]
        r = rho_num(sg == 1 ? :Atopp : :Atopm, s1, 1 - s1, s2, 1 - s2)
        worst = max(worst, abs(f(0) / r[1] - 1), abs(f(2) / r[2] - 1))
    end
    @printf("(2) case A closed weight (genus-one fibre) vs barycentric weight: max rel. diff %.1e\n", worst)
end
# (3) complex dilogarithm against quadrature of -log(1-z s)/s
let worst = 0.0
    for z in (0.3 + 0.2im, -2.5 + 0.1im, 0.9 - 0.4im, 1.5 + 1.5im, -0.2 - 3im, 0.6 + 0.0im)
        ref = quadgk(s -> -log(1 - z * s) / s, 0, 1; rtol = 1e-13)[1]
        worst = max(worst, abs(li2(complex(z)) - ref))
    end
    @printf("(3) li2 vs quadrature: %.1e\n", worst)
end
