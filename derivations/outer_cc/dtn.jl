# Matching through the outer Dirichlet-to-Neumann map, in channel space.
#
# The decaying solutions of the coupled equations satisfy F'(ρ0) = Y(ρ0, E) F(ρ0). For the
# inner function Ψ_in = Σ c_j Φ_j the channel vectors on the shell are the projections
#   F = ρ^{5/2} ∫ Ψ sin φ cos φ g_k(φ) P̃_l(x) dφ dx,   G = the same with ∂_ρ Ψ,
# over the half shell r1 ≥ r2, and Ψ_in continues into a decaying outer solution when
#   G - (Y - 5/(2ρ0)) F = 0.
# Rows: this residual projected on the first Nr adiabatic channel functions at ρ0. Unknowns:
# the inner constants only; the outer amplitudes are eliminated (they are F). The measure is
#   R(E) = min_c ‖X_rᵀ(G - Y'F) c‖ / ‖X_rᵀ G c‖,   E* = argmin R(E).
# Compared with matching node values, the l > L part of Ψ_in (the cusp tail) is projected out
# instead of being fitted.
#
# Quadrature: the harness stores the inner columns on the m × m Gauss-Legendre grid in
# (X, Y), where they are smooth. They are interpolated (barycentric, tensor) to a product
# grid in (φ, θ) with panels refined towards φ = π/4 and θ = 0, where Ψ(φ, θ) has the r12
# cone, and integrated there against the surface basis.
include("match_cc.jl")

function graded(a, b, p, J; left = false, right = false)
    xg, wg = HSCC.gl(p)
    edges =
        right ? vcat([0.0], [1 - 2.0^-j for j = 1:J], [1.0]) :
        left ? vcat([0.0], [2.0^-j for j = J:-1:0]) : [0.0, 1.0]
    x = Float64[]
    w = Float64[]
    for i = 1:(length(edges)-1)
        lo, hi = a + (b - a) * edges[i], a + (b - a) * edges[i+1]
        append!(x, lo .+ (hi - lo) .* (xg .+ 1) ./ 2)
        append!(w, wg .* (hi - lo) ./ 2)
    end
    x, w
end
function quadnodes(; p = 20, J = 5)
    φs, wφ = graded(0.0, π / 4, p, J; right = true)
    θs, wθ = graded(0.0, π, p, J; left = true)
    φs, wφ, θs, wθ
end
# n × (nodes) matrix of the projection F = ρ^{5/2} Pq Ψ(nodes)
function proj_matrix(s::HSCC.System, φs, wφ, θs, wθ)
    Pq = zeros(size(s), length(φs) * length(θs))
    Pθ = [HSCC.plegendre(s.L, cos(θ)) for θ in θs]
    Threads.@threads for i in eachindex(φs)
        g, _, _ = HSCC.gbasis(s.N, φs[i])
        sc = sin(φs[i]) * cos(φs[i])
        for j in eachindex(θs)
            q = i + (j - 1) * length(φs)
            c = wφ[i] * wθ[j] * sin(θs[j]) * sc
            for l = 0:s.L, k = 1:s.N
                Pq[l*s.N+k, q] = c * g[k] * Pθ[j][l+1]
            end
        end
    end
    Pq
end
# (nodes) × m² barycentric interpolation from the harness grid
function interp_matrix(sh, φs, θs)
    m = sh.m
    xs = [Float64(2 * (sh.α[i, 1] - sh.β[i, 1]) / π) for i = 1:m]
    bw = [1 / prod(xs[j] - xs[k] for k = 1:m if k != j) for j = 1:m]
    bw ./= maximum(abs, bw)
    row(t) = (a = bw ./ (t .- xs); a ./ sum(a))
    Iq = zeros(length(φs) * length(θs), m^2)
    Threads.@threads for i in eachindex(φs)
        for j in eachindex(θs)
            φ, θ = φs[i], θs[j]
            β =
                2 * atan(
                    sqrt((1 - sin(2φ)) + 2sin(2φ) * sin(θ / 2)^2),
                    sqrt((1 - sin(2φ)) + 2sin(2φ) * cos(θ / 2)^2),
                )
            X, Y = 2φ - β, 2φ + β
            bx, by = row(2X / π), row(2(Y - π) / π)
            Iq[i+(j-1)*length(φs), :] = vec(bx * by')
        end
    end
    Iq
end

struct DtN
    Es::Vector{Float64}
    M::Vector{Matrix{Double64}}     # X_rᵀ(G - Y'F)
    Nm::Vector{Matrix{Double64}}    # X_rᵀ G
end
function DtN(sh, cc, PI, r, K, Nr; kfree = sh.kfree, nodes = 1:(length(sh.Es)-1))
    nc = count(f -> f[1] <= kfree, sh.frees)
    ρ = Float64(sh.ρs[r])
    M = Matrix{Double64}[]
    Nm = Matrix{Double64}[]
    for iE in nodes
        V, D = sh.data[(iE, K, r)]
        m2 = size(V, 1) * size(V, 2)
        F = ρ^2.5 .* (PI * reshape(V, m2, :)[:, 1:(nc+1)])
        G = ρ^2.5 .* (PI * reshape(D, m2, :)[:, 1:(nc+1)])
        X, YX = cc.out[(iE, r)]
        XG = Double64.(X[:, 1:Nr])' * G
        push!(Nm, XG)
        push!(M, XG - Double64.(YX[:, 1:Nr])' * F)
    end
    DtN(Float64.(sh.Es[nodes]), M, Nm)
end
function at(p::DtN, E)
    ℓ = Double64.(lagrange(p.Es, E))
    sum(ℓ[i] * p.M[i] for i in eachindex(ℓ)), sum(ℓ[i] * p.Nm[i] for i in eachindex(ℓ))
end
# smallest generalised singular value of (M, N) and its vector
function gsv(M, Nm)
    cn = [norm(view(Nm, :, j)) for j in axes(Nm, 2)]
    Rf = qr(Nm ./ cn').R
    F = svd(M ./ cn' / Rf)
    c = (Rf \ F.V[:, end]) ./ cn
    (; σ = Float64(F.S[end]), c, σ2 = Float64(F.S[end-1]))
end
function solve_dtn(p::DtN; nscan = 9)
    lo, hi = extrema(p.Es)
    f(E) = gsv(at(p, E)...).σ^2
    xs = range(lo, hi; length = nscan)
    fs = f.(xs)
    i = argmin(fs)
    edge = i == 1 || i == nscan
    E = xs[i]
    δ = step(xs)
    for it = 1:6
        f0, fm, fp = f(E), f(E - δ), f(E + δ)
        den = fm - 2 * f0 + fp
        den > 0 || break
        E = clamp(E + clamp(δ * (fm - fp) / (2den), -δ, δ), lo, hi)
        δ = max(δ / 6, 2e-7)
    end
    g = gsv(at(p, E)...)
    (; E, edge, res = g.σ, σ2 = g.σ2, a21 = Float64(g.c[2] / g.c[1]), c = g.c)
end

# Hylleraas channel vectors F, G on the shells (cached), for the defect of the outer map on
# exact data and the first-order energy estimate δE = -½ P Fᵀ(Y'F - G) / FᵀF,
# P = ρ0⁵⟨Ψ²⟩/∫Ψ² from ../matching/out_predict_*.txt.
function hyl_nodes(ρs, φs, θs)
    file = joinpath(
        cachedir(),
        @sprintf("hyl_cc_%s_%d_%d.jls", join(ρs, "_"), length(φs), length(θs)),
    )
    isfile(file) && return deserialize(file)
    h = deserialize(joinpath(cachedir(), "hylleraas_12.jls"))
    ev(ρ, φ, θ) = hyl_eval(h, ρ * cos(big(φ)), ρ * sin(big(φ)), cos(big(θ)))
    out = Dict{Int,Any}()
    δ = big(10)^-20
    for (r, ρ) in enumerate(big.(ρs))
        V = zeros(length(φs) * length(θs))
        D = zeros(length(φs) * length(θs))
        Threads.@threads for i in eachindex(φs)
            for j in eachindex(θs)
                q = i + (j - 1) * length(φs)
                V[q] = ev(ρ, φs[i], θs[j])
                D[q] = (ev(ρ + δ, φs[i], θs[j]) - ev(ρ - δ, φs[i], θs[j])) / (2δ)
            end
        end
        out[r] = (V, D)
    end
    serialize(file, out)
    out
end

if abspath(PROGRAM_FILE) == @__FILE__()
    tag = ARGS[1]
    L, N = parse.(Int, ARGS[2:3])
    η, ρmax = parse.(Float64, ARGS[4:5])
    Nrs = parse.(Int, split(ARGS[6], ","))
    p, J = length(ARGS) > 6 ? parse.(Int, split(ARGS[7], ",")) : (20, 5)
    sh = loadshell(tag)
    cc = deserialize(ccfile(tag, L, N, η, ρmax))
    sys = HSCC.System(L, N)
    φs, wφ, θs, wθ = quadnodes(; p, J)
    BLAS.set_num_threads(4)
    Pq = proj_matrix(sys, φs, wφ, θs, wθ)
    PI = Double64.(Pq * interp_matrix(sh, φs, θs))
    BLAS.set_num_threads(1)
    nE = length(sh.Es)
    Kmax = maximum(sh.Ks)
    E0 = Float64(Eref)
    @printf(
        "DtN: tag %s  L=%d N=%d η=%g ρmax=%g  quad p=%d J=%d (%d nodes)  (inner: k ≤ %d, K = %d, m = %d)\n",
        tag,
        L,
        N,
        η,
        ρmax,
        p,
        J,
        size(Pq, 2),
        sh.kfree,
        Kmax,
        sh.m
    )
    println("ρ0    Nr    E*-Eref      σmin      σ2       a21-ref")
    for r in eachindex(sh.ρs)
        Float64(sh.ρs[r]) > 3.6 && continue
        res = Vector{Any}(undef, length(Nrs))
        Threads.@threads :dynamic for j in eachindex(Nrs)
            Nr = min(Nrs[j], size(cc.out[(1, r)][1], 2))
            res[j] = (Nr, solve_dtn(DtN(sh, cc, PI, r, Kmax, Nr)))
        end
        for (Nr, s) in res
            @printf(
                "%.1f %4d   %+.3e%s  %.2e  %.2e  %+.1e\n",
                Float64(sh.ρs[r]),
                Nr,
                s.E - E0,
                s.edge ? "*" : " ",
                s.res,
                s.σ2,
                s.a21 - a21ref
            )
        end
        flush(stdout)
    end
end
