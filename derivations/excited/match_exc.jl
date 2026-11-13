# Matching of the Fock family to the decaying outer solutions at any E below the He⁺(1s)
# threshold: the Dirichlet-to-Neumann rows of ../outer_cc/dtn.jl, evaluated directly at each
# E (the outer matrix Y(ρ0, E) has poles in E and cannot be interpolated; the inner channel
# vectors F(E), G(E) are entire in E and are interpolated from the Chebyshev nodes of the
# shell data).
#
#   R(E)  = min_c ‖X_rᵀ(G - Y'F)c‖ / ‖X_rᵀ G c‖                     (as in dtn.jl)
#   Rg(E) = min_c ‖X_rᵀ(1 + Y'²)^{-1/2}(G - Y'F)c‖ / ‖[X_rᵀF; X_rᵀG]c‖
# Rg is the distance of the inner Cauchy data (Fc, Gc) from the graph {(f, Y'f)} of the outer
# map, relative to their norm. It is bounded and has no poles where Y has them.
include(joinpath(@__DIR__, "..", "outer_cc", "dtn.jl"))
include("far.jl")

struct Inner
    Es::Vector{Double64}                        # E nodes as the shell run used them
    ρs::Vector{Float64}
    F::Dict{Tuple{Int,Int},Matrix{Double64}}    # (node, shell) → n × (1 + constants)
    G::Dict{Tuple{Int,Int},Matrix{Double64}}
    held::Vector{Int}                           # E indices of the shell data not used as nodes
    Eall::Vector{Float64}
end
# `shells`: indices into sh.ρs; `nodes`: indices of the E nodes used for interpolation.
function Inner(
    sh,
    sys::HSCC.System,
    shells,
    nodes;
    K = maximum(sh.Ks),
    kfree = sh.kfree,
    p = 20,
    J = 5,
    extra = Int[],
)
    φs, wφ, θs, wθ = quadnodes(; p, J)
    PI = Double64.(proj_matrix(sys, φs, wφ, θs, wθ) * interp_matrix(sh, φs, θs))
    nc = count(f -> f[1] <= kfree, sh.frees)
    F = Dict{Tuple{Int,Int},Matrix{Double64}}()
    G = Dict{Tuple{Int,Int},Matrix{Double64}}()
    for (q, iE) in enumerate(vcat(nodes, extra)), (j, r) in enumerate(shells)
        V, D = sh.data[(iE, K, r)]
        m2 = size(V, 1) * size(V, 2)
        ρ = Float64(sh.ρs[r])
        F[(q, j)] = ρ^2.5 .* (PI * reshape(V, m2, :)[:, 1:(nc+1)])
        G[(q, j)] = ρ^2.5 .* (PI * reshape(D, m2, :)[:, 1:(nc+1)])
    end
    Inner(
        Double64.(sh.Es[nodes]),
        Float64.(sh.ρs[shells]),
        F,
        G,
        collect(length(nodes) .+ (1:length(extra))),
        Float64.(sh.Es[vcat(nodes, extra)]),
    )
end
function inner_at(inn::Inner, j, E)
    ℓ = lagrange(inn.Es, Double64(E))
    sum(ℓ[i] * inn.F[(i, j)] for i in eachindex(ℓ)),
    sum(ℓ[i] * inn.G[(i, j)] for i in eachindex(ℓ))
end

# Rows: the first Nr adiabatic channel vectors at each shell.
rows(o::Outer, Nr) = [HSCC.adiabatic(o.sA, ρ).vectors[:, 1:Nr] for ρ in o.ρs]

# One shell at one energy. Y is the outer matrix at the shell (without the -5/(2ρ) shift).
function matchone(F, G, Y, X, ρ; graph = false)
    Yp = Y - 2.5 / ρ * I
    XG = Double64.(X)' * G
    M = XG - Double64.(Yp * X)' * F
    g = gsv(M, XG)
    ev = eigvals(Symmetric(Y))
    rg = NaN
    if graph
        e = eigen(Symmetric(Yp))
        Wg = e.vectors * Diagonal(1 ./ sqrt.(1 .+ e.values .^ 2)) * e.vectors'
        Mg = Double64.(Wg * X)' * G - Double64.(Yp * Wg * X)' * F
        rg = gsv(Mg, vcat(Double64.(X)' * F, XG)).σ
    end
    (;
        σ = g.σ,
        σ2 = g.σ2,
        c = g.c,
        rg,
        npos = count(>(0), ev),
        ymax = ev[end],
        ymin = ev[1],
    )
end

# R at a batch of energies for all shells of `o` (shell j of o ↔ shell j of inn): out[q][j].
function matchEs(o::Outer, inn::Inner, X, Es; graph = false, start = :k)
    Ys = outerY_batch(o, Es; start)
    ns = length(o.ρs)
    r = [Vector{Any}(undef, ns) for _ in Es]
    Threads.@threads for p = 1:(ns*length(Es))
        q, j = fldmod1(p, ns)
        r[q][j] = matchone(inner_at(inn, j, Es[q])..., Ys[q][j], X[j], o.ρs[j]; graph)
    end
    r
end

# Local minima of σ² near the energies E0s, for all shells and all roots at once. Each round
# evaluates three energies per root (shared by the shells; all roots in one batch of outer
# sweeps) and every shell takes the minimum of its own parabola; the next round is centred on
# the median over the shells with a six times smaller spacing, down to δmin. The parabola is
# exact only for spacings small against the distance to the next pole of Y, which shrinks
# like ν⁻³ up the Rydberg series: with δmin = 2e-7 for all states the roots of n = 10 came out
# shell dependent at 1e-10, hence the per-root δmin (see roots.jl).
function refine_many(
    o::Outer,
    inn::Inner,
    X,
    E0s,
    δ0s;
    δmin = fill(2e-7, length(E0s)),
    start = :k,
)
    ns = length(o.ρs)
    nr = length(E0s)
    Ec = float.(collect(E0s))
    δ = float.(collect(δ0s))
    active = trues(nr)
    res = [Vector{Any}(undef, ns) for _ = 1:nr]
    while any(active)
        idx = findall(active)
        Es = reduce(vcat, [[Ec[k] - δ[k], Ec[k], Ec[k] + δ[k]] for k in idx])
        r = matchEs(o, inn, X, Es; start)
        for (m, k) in enumerate(idx)
            rm, r0, rp = r[3m-2], r[3m-1], r[3m]
            Ej = zeros(ns)
            for j = 1:ns
                fm, f0, fp = rm[j].σ^2, r0[j].σ^2, rp[j].σ^2
                den = fm - 2 * f0 + fp
                Ej[j] = den > 0 ? Ec[k] + δ[k] * (fm - fp) / (2den) : NaN
                σ = den > 0 ? sqrt(max(f0 - (fm - fp)^2 / (8den), 0.0)) : NaN
                res[k][j] = (; E = Ej[j], σ, mid = r0[j])
            end
            good = sort(filter(isfinite, Ej))
            # next centre: the median shell (a shell whose inner family fails must not drag
            # the others), moved by at most 3δ
            isempty(good) ||
                (Ec[k] += clamp(good[(length(good)+1)÷2] - Ec[k], -3δ[k], 3δ[k]))
            (δ[k] <= 1.5 * δmin[k] || isempty(good)) && (active[k] = false)
            δ[k] = max(δ[k] / 6, δmin[k])
        end
    end
    res
end

# ‖c₀ F₀‖ / ‖F c‖ in channel space on shell j: how much of the constant-free chain Φ₀ is
# cancelled by the terms carrying the constants.
function cancellation(inn::Inner, j, E, c)
    F, _ = inner_at(inn, j, E)
    Float64(norm(F[:, 1] * c[1]) / norm(F * c))
end

# Settings. `BASE` is the production setting of the outer side.
const BASE = (;
    L = 16,
    N = 24,
    η = 0.01,
    ρa = 8.0,
    LB = 4,
    NB = 28,
    σ = 4.0,
    Nc = 10000,
    ηB = 0.0025,
    ρmax = 400.0,
)
function config(args; base...)
    c = (; base...)
    for a in args
        k, v = split(a, "=")
        val =
            occursin(r"^-?\d+$", v) ? parse(Int, v) :
            something(tryparse(Float64, v), String(v))
        c = merge(c, NamedTuple{(Symbol(k),)}((val,)))
    end
    c
end
# Shell data set and its E nodes: `exc` has 14 Chebyshev nodes and two held-out energies.
# (EXC_TAG / EXC_NODES select a partial data set for tests.)
const TAG = get(ENV, "EXC_TAG", "exc")
const NODES = 1:parse(Int, get(ENV, "EXC_NODES", "14"))
