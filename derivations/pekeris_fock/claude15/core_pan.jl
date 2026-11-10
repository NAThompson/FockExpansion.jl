# Evaluator of the panel core of psi40 and its check.
#   core_pan = Z P1 + Z^2 P2 + Z^3 P3,
#   P1 = L4+[-2 V0 Fa1],  P2 = L4+[2 V1 Fa1 - 2 V0 (Fa2 + Fr2)],  P3 = L4+[2 V1 (Fa2 + Fr2)],
#   Faj = Z^j part of the two F_a panels, Fr2 = the two F_r panels (Z^2 only), V0 = 1/xi, V1 = 1/r1 + 1/r2.
# Each of the 12 functions L4+[V_c x panel p] (c = e2, -e1, +e1; p = ap, am, r1, r2; two charge powers at once) comes from
# an integral representation only:
#   method = :two    matching centre: 2-D elementary (rep2d.jl); cases V, O: 2-D with the closed-form (dilogarithmic) areal
#                    density (closed_density.jl); case A: 2-D with the density as a 1-D genus-one fibre integral (density.jl)
#   method = :three  matching: as above; all others from the uniform 3-D elementary representation (rep3d.jl)
# usage: julia -t 8 --project=../../.. core_pan.jl [npts]
include("closed_density.jl")
function pieces(α, θ; method = :two, h = 1 / 12, h3 = 1 / 6)
    x = xvec(α, θ)
    f(c, p) = (c, p) in MATCH ? piece2d(c, p, x; h) : method === :three ? piece3d(c, p, x; h = h3) :
              piece_density(c, p, x; h, rho = case_of(c, p) === :A ? rho_num : rho_hybrid)
    Dict((c, p) => f(c, p) for c in 0:2, p in PANELS)
end
function core_pan(α, θ; kw...)
    A = pieces(α, θ; kw...)
    a(c, j) = A[(c, :ap)][j] + A[(c, :am)][j]
    r(c) = A[(c, :r1)][2] + A[(c, :r2)][2]
    (-2a(0, 1), 2(a(1, 1) + a(2, 1)) - 2(a(0, 2) + r(0)), 2(a(1, 2) + a(2, 2) + r(1) + r(2))), A
end
if abspath(PROGRAM_FILE) == @__FILE__
    include("ref_spectral.jl")
    include("../claude13/psi40_sectors.jl")
    npts = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 4
    rows = [parse.(BigFloat, split(l)) for l in Iterators.take(eachline(joinpath(@__DIR__, "../claude9/spec40.txt")), npts)]
    R = Ref(40)
    g = R.g; n = g.n
    # classical part of psi30 by charge: D1, D2 from `FockExpansion.classical` (cubic in Z) on the grid
    fold(a) = a <= π / 2 ? a : π - a
    cl(Z) = [FE.classical(fold(g.α[i, k]), g.β[i, k], Z) for i = 1:n, k = 1:n]
    f0, fp, fm, f2 = cl(0.0), cl(1.0), cl(-1.0), cl(2.0)
    D2 = (fp .+ fm) ./ 2 .- f0
    D3 = (f2 .- f0 .- 4 .* D2 .- (fp .- fm)) ./ 6
    D1 = (fp .- fm) ./ 2 .- D3
    p41 = [FE.psi41_z2(g.α[i, k], acos(clamp(cos(g.β[i, k]) / sin(g.α[i, k]), -1, 1))) for i = 1:n, k = 1:n]
    wV0, wV1 = wV(R, 0), wV(R, 1) .+ wV(R, 2)
    cc1 = lplus(R, -2 .* wV0 .* D1)
    cc2 = lplus(R, 12 .* g.w .* p41 .+ 2 .* wV1 .* D1 .- 2 .* wV0 .* D2)
    cc3 = lplus(R, 2 .* wV1 .* D2)
    # spectral panel core, for comparison
    Fa(j) = Fgrid(R, :ap, j) .+ Fgrid(R, :am, j); Fr = Fgrid(R, :r1, 2) .+ Fgrid(R, :r2, 2)
    sp = (lplus(R, -2 .* wV0 .* Fa(1)), lplus(R, 2 .* wV1 .* Fa(1) .- 2 .* wV0 .* (Fa(2) .+ Fr)), lplus(R, 2 .* wV1 .* (Fa(2) .+ Fr)))
    core_pan(1.0, 1.0)   # compile
    println("columns: (alpha, theta) | P1 P2 P3 (2-D representations) | P - spectral panel core | P - (C_j - X_j - classical core_j) | time | 3-D minus 2-D")
    worst = zeros(3)
    for (i, r) in enumerate(rows)
        a, t = Float64(r[1]), Float64(r[2])
        tm = @elapsed P, _ = core_pan(a, t)
        e = explicit_sectors(parts13(a, t))
        tgt = (Float64(r[4]) - e.X1 - interp(g, cc1, a, t), Float64(r[5]) - interp(g, cc2, a, t), Float64(r[6]) - e.X3 - interp(g, cc3, a, t))
        s = ntuple(j -> interp(g, sp[j], a, t), 3)
        worst .= max.(worst, abs.(P .- tgt))
        @printf("(%.4f, %.4f)  % .14f % .14f % .14f | %.1e %.1e %.1e | %.1e %.1e %.1e | %.2f s", a, t, P..., (P .- s)..., (P .- tgt)..., tm)
        if i <= 3
            tm3 = @elapsed P3, _ = core_pan(a, t; method = :three)
            @printf(" | %.1e %.1e %.1e (%.1f s)", (P3 .- P)..., tm3)
        end
        println()
    end
    @printf("max |P_j - (C_j - X_j - classical core_j)| over %d points: %.1e %.1e %.1e\n", length(rows), worst...)
end
