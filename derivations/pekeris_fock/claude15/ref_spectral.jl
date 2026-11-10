# Reference values: spectral L4+ (pure inverse of Lambda^2 - 32 on S^3, all degree-2 harmonics removed) of
# V_c x F_p^(j) for every panel p, centre c, charge power j.  Float64, grid n.
include("panels.jl")
include("../claude9/fock_spectral_copy.jl")
function interp(g::SGrid{T}, F, α, θ) where {T}
    P = T(π)
    β = acos(sin(α) * cos(θ))
    tx, ty = 2(α - β) / P, 2(α + β - P) / P
    x = [cos(P * (j + T(1) / 2) / g.n) for j = 0:g.n-1]
    bw = [(-1)^j * sin(P * (j + T(1) / 2) / g.n) for j = 0:g.n-1]
    ax = bw ./ (tx .- x)
    ay = bw ./ (ty .- x)
    (ax' * F * ay) / (sum(ax) * sum(ay))
end
struct Ref{T}
    g::SGrid{T}; o::SOps{T}; H::Vector{Matrix{T}}; mom::Dict{Symbol,NTuple{2,Matrix{T}}}
end
function Ref(n; T = Float64, rtol = 1e-14)
    g = SGrid(T, n)
    mom = Dict(p => (m = [moments(p, g.α[i, j], g.β[i, j]; rtol) for i = 1:n, j = 1:n]; (first.(m), last.(m))) for p in PANELS)
    Ref{T}(g, SOps(g, 32), sharmonics(g, 4), mom)
end
# weighted Coulomb factor w*V_c (finite on the rectangle)
function wV(R::Ref, c)
    g = R.g; a, b = g.α, g.β
    c == 0 ? 2sqrt(eltype(a)(2)) .* sin.(a) .* cos.(b ./ 2) : c == 1 ? 4 .* sin.(a ./ 2) .* sin.(b) : 4 .* cos.(a ./ 2) .* sin.(b)
end
# pure solve of (Lambda^2-32) psi = h for h given as a grid function (unweighted), any symmetry
function lplus(R::Ref, wh)
    g = R.g
    for h in R.H    # project the source: the Sylvester solve drops the resonant pairs
        wh = wh .- g.w .* (sum(g.W ./ g.w .* wh .* h) / sip(g, h, h)) .* h
    end
    ssolve(g, R.o, wh, R.H)
end
function Fgrid(R::Ref, p, j)
    g = R.g
    c = [cpoly(p, j, by2(p, cos(g.α[i, k]), cos(g.β[i, k]))...) for i = 1:g.n, k = 1:g.n]
    first.(c) .* R.mom[p][1] .+ last.(c) .* R.mom[p][2]
end
piece(R::Ref, c, p, j) = lplus(R, wV(R, c) .* Fgrid(R, p, j))
if abspath(PROGRAM_FILE) == @__FILE__
    pts = ((0.7, 1.1), (1.3, 2.4), (2.2, 0.6))
    Rs = Dict(n => Ref(n) for n in (24, 32, 48))
    for c in 0:2, p in PANELS, j in 1:2
        (p in (:r1, :r2) && j == 1) && continue
        sol = Dict(n => piece(Rs[n], c, p, j) for n in keys(Rs))
        v(n) = [interp(Rs[n].g, sol[n], a, t) for (a, t) in pts]
        @printf("c=%d %s j=%d  v48 = % .13f % .13f % .13f  |24-48| = %.1e |32-48| = %.1e\n", c, p, j, v(48)..., maximum(abs, v(24) - v(48)), maximum(abs, v(32) - v(48)))
    end
end
