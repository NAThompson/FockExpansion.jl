# The precise remainder: with psi30 = sum_j Z^j psi30^(j) at E = a21 = 0 (psi30^(0) = xi(1+2v)/72, psi30^(3) = -sigma(2+5s)/36),
#   C1 = X1 + L4+[-2 V0 psi30^(1)],   C3 = X3 + L4+[2 V1 psi30^(2)],   C2 = L4+[12 psi41^(2) + 2 V1 psi30^(1) - 2 V0 psi30^(2)],
# X1, X3 closed (psi40_sectors.jl). Checked with the repo Green's function (Float64) against the 60-digit charge sectors
# C0..C4 of claude9/spec40.txt.
include("psi40_sectors.jl")
rows = [parse.(BigFloat, split(l)) for l in eachline(joinpath(@__DIR__, "../claude9/spec40.txt"))]
p30(a, t, Z) = FE.psi30(a, t; Z, E = 0.0, a21 = 0.0)
function charges30(a, t)   # psi30^(1), psi30^(2) from Z = 1, 2 and the closed Z^0, Z^3 parts (psi30 needs Z > 0)
    ξ = FE.xi_stable(a, t); s = sin(a); σ = cos(a / 2) + sin(a / 2); v = 1 - ξ^2
    f0, f3 = ξ * (1 + 2v) / 72, -σ * (2 + 5s) / 36
    g1, g2 = p30(a, t, 1.0) - f0 - f3, p30(a, t, 2.0) - f0 - 8 * f3   # (8f3 would be a Float32 literal)
    f2 = (g2 - 2g1) / 2
    g1 - f2, f2
end
for r in rows[[1, 2, 3]]
    a, t = Float64(r[1]), Float64(r[2])
    function src(j)
        (x, y) -> begin
            ξ = FE.xi_stable(x, y); V1 = 1 / sin(x / 2) + 1 / cos(x / 2)
            f1, f2 = charges30(x, y)
            j == 1 ? -2 * f1 / ξ : j == 3 ? 2V1 * f2 : 12FE.psi41_z2(x, y) + 2V1 * f1 - 2 * f2 / ξ
        end
    end
    e = explicit_sectors(parts13(a, t))
    g = [FE.solve_k4_symmetric(src(j), a, t) for j = 1:3]
    @printf("(%.3f, %.3f)  C1 - X1 - core1 = %.1e   C2 - core2 = %.1e   C3 - X3 - core3 = %.1e   (|core| = %.1e %.1e %.1e)\n", a, t,
        Float64(r[4]) - e.X1 - g[1], Float64(r[5]) - g[2], Float64(r[6]) - e.X3 - g[3], abs(g[1]), abs(g[2]), abs(g[3]))
end
