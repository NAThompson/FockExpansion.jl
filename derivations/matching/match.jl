# Matching of the inner (Fock) and outer (He⁺(1s) + e) solutions on a shell ρ = ρ0.
#
# Unknowns at fixed E: c = (λ, λ a_1, ..., λ a_N) with Ψ_in = λ(Φ₀ + Σ a_j Φ_j); the outer
# 1s series has a single amplitude, set to 1. Rows: the nodes of the m × m Gauss-Legendre
# grid in (X, Y) with α ≤ αc ≤ π/2 (the other half is its mirror image), weighted by the
# square root of the S³ quadrature weight, once for the value and once for s·∂_ρ:
#   R(E) = min_c ‖A(E) c - b(E)‖ / ‖b(E)‖,   A = [√W Φ; s √W ∂_ρΦ],  b likewise from Ψ_out.
# E* = argmin R(E). A and b are known at Chebyshev nodes in E and interpolated (Lagrange);
# the interpolation is checked against a held-out energy.
using DoubleFloats, GenericLinearAlgebra, LinearAlgebra, Printf, Serialization
include("outer.jl")
include("shell.jl")

const Eref = big"-2.903724377034119598311159245194404446696905"
const a21ref = 0.47674787900

# Partial sums over the outer order: value[J+1], J = 0..Jmax, of f(r>, r<, θ).
function fouter_all(o, R, r, θ, Jmax)
    c = cos(θ)
    pre = exp(-o.κ * R) * R^(o.σ - 1)
    s = zero(R)
    out = Vector{typeof(s)}(undef, Jmax + 1)
    for j = 0:Jmax
        for l = 0:j
            haskey(o.g, (j, l)) || continue
            s += R^(-j) * evalg(o.g[(j, l)], r) * legendre(l, c)
        end
        out[j+1] = pre * s
    end
    out
end
function Ψouter_all(o, ρ, α, θ, Jmax; sym = :max)
    r1, r2 = ρ * cos(α / 2), ρ * sin(α / 2)
    R, r = max(r1, r2), min(r1, r2)
    sym == :sum ? fouter_all(o, R, r, θ, Jmax) + fouter_all(o, r, R, θ, Jmax) :
    fouter_all(o, R, r, θ, Jmax)
end

# Outer value and ρ-derivative at the shell nodes for every E node, ρ and J: arrays
# [node, J+1] as Double64, keyed (iE, iρ). Cached next to the shell data.
function outer_shell(sh, tag; Jmax = 8, sym = :max, h = big(10)^-25)
    file = joinpath(cachedir(), "$(tag)_outer_$(sym)_J$(Jmax).jls")
    isfile(file) && return deserialize(file)
    α, β = BigFloat.(sh.α), BigFloat.(sh.β)
    θ = [acos(clamp(cos(b) / sin(a), -1, 1)) for (a, b) in zip(α, β)]
    out = Dict{Tuple{Int,Int},Any}()
    lk = ReentrantLock()
    Threads.@threads :dynamic for iE in eachindex(sh.Es)
        o = outer(sh.Es[iE], Jmax)
        for (r, ρ) in enumerate(sh.ρs)
            ρ = BigFloat(ρ)
            V = zeros(Double64, length(α), Jmax + 1)
            D = zeros(Double64, length(α), Jmax + 1)
            for i in eachindex(α)
                α[i] > big(π) / 2 && continue       # mirror half, not used
                v = Ψouter_all(o, ρ, α[i], θ[i], Jmax; sym)
                vp = Ψouter_all(o, ρ + h, α[i], θ[i], Jmax; sym)
                vm = Ψouter_all(o, ρ - h, α[i], θ[i], Jmax; sym)
                V[i, :] = Double64.(v)
                D[i, :] = Double64.((vp - vm) / (2h))
            end
            lock(lk) do
                out[(iE, r)] = (V, D)
            end
        end
    end
    serialize(file, out)
    out
end

# Leading order of the closed He⁺(n = 2) channels, as two more outer functions with free
# amplitudes: e^{-κ₂ r>} r>^{(Z-1)/κ₂ - 1} φ(r<, θ), κ₂ = √(2(-Z²/8 - E)), with
# φ_2s = (1 - Z r</2) e^{-Z r</2} and φ_2p = r< e^{-Z r</2} cos θ. Their own 1/r> corrections
# and the 2s-2p dipole coupling (which changes the power of r>) are not included.
function closed_shell(sh, tag; h = big(10)^-25)
    file = joinpath(cachedir(), "$(tag)_closed.jls")
    isfile(file) && return deserialize(file)
    α, β = BigFloat.(sh.α), BigFloat.(sh.β)
    out = Dict{Tuple{Int,Int},Any}()
    function f2(E, ρ, a, b)
        κ2 = sqrt(2(-Z^2 / 8 - E))
        R, r = ρ * cos(a / 2), ρ * sin(a / 2)
        pre = exp(-κ2 * R - Z * r / 2) * R^((Z - 1) / κ2 - 1)
        [pre * (1 - Z * r / 2), pre * r * cos(b) / sin(a)]
    end
    for iE in eachindex(sh.Es), (r, ρ) in enumerate(BigFloat.(sh.ρs))
        V = zeros(Double64, length(α), 2)
        D = zeros(Double64, length(α), 2)
        for i in eachindex(α)
            α[i] > big(π) / 2 && continue
            V[i, :] = Double64.(f2(sh.Es[iE], ρ, α[i], β[i]))
            D[i, :] = Double64.(
                (f2(sh.Es[iE], ρ + h, α[i], β[i]) - f2(sh.Es[iE], ρ - h, α[i], β[i])) /
                (2h),
            )
        end
        out[(iE, r)] = (V, D)
    end
    serialize(file, out)
    out
end

lagrange(xs, x) = [
    prod((x - xs[q]) / (xs[i] - xs[q]) for q in eachindex(xs) if q != i) for
    i in eachindex(xs)
]

# One matching problem: shell r (index), inner truncation K, constants with k ≤ kfree, outer
# order J, angular cutoff αc, derivative scale s. `nodes` are the E-node indices used for
# interpolation.
struct Problem
    Es::Vector{Float64}
    A::Vector{Matrix{Double64}}
    b::Vector{Vector{Double64}}
    frees::Vector{Tuple{Int,Int}}
end
function Problem(
    sh,
    ou,
    r,
    K,
    J;
    kfree = sh.kfree,
    αc = π / 2,
    s = 1.0,
    nodes = 1:7,
    parts = (:value, :deriv),
    wpow = 0.5,
    closed = nothing,
)
    nc = count(f -> f[1] <= kfree, sh.frees)
    rows = [i for i in eachindex(sh.α) if sh.α[i] <= min(αc, π / 2)]
    w = Double64.(sh.W[rows]) .^ wpow
    A = Matrix{Double64}[]
    b = Vector{Double64}[]
    for iE in nodes
        V, D = sh.data[(iE, K, r)]
        m2 = size(V, 1) * size(V, 2)
        Vm = reshape(V, m2, :)[rows, 1:(nc+1)]
        Dm = reshape(D, m2, :)[rows, 1:(nc+1)]
        Vo, Do = ou[(iE, r)]
        if closed !== nothing      # extra unknowns: amplitudes of the closed channels
            Vm = hcat(Vm, -closed[(iE, r)][1][rows, :])
            Dm = hcat(Dm, -closed[(iE, r)][2][rows, :])
        end
        blocks = Matrix{Double64}[]
        rhs = Vector{Double64}[]
        :value in parts && (push!(blocks, w .* Vm); push!(rhs, w .* Vo[rows, J+1]))
        :deriv in parts &&
            (push!(blocks, s .* w .* Dm); push!(rhs, s .* w .* Do[rows, J+1]))
        push!(A, reduce(vcat, blocks))
        push!(b, reduce(vcat, rhs))
    end
    Problem(Float64.(sh.Es[nodes]), A, b, sh.frees[1:nc])
end

function at(p::Problem, E)
    ℓ = Double64.(lagrange(p.Es, E))
    sum(ℓ[i] * p.A[i] for i in eachindex(ℓ)), sum(ℓ[i] * p.b[i] for i in eachindex(ℓ))
end
# Least squares with unit columns and a relative singular value cutoff.
function lsq(A, b; rcond = 1e-13)
    cn = [norm(view(A, :, j)) for j in axes(A, 2)]
    F = svd(A ./ cn')
    keep = F.S .> rcond * F.S[1]
    c = (F.V[:, keep] * ((F.U[:, keep]' * b) ./ F.S[keep])) ./ cn
    (; c, res = norm(A * c - b) / norm(b), S = F.S, rank = count(keep))
end
residual(p::Problem, E; kw...) = Float64(lsq(at(p, E)...; kw...).res)

# argmin of f on [a, b]: scan, then golden section around the best scan point.
function argmin_scan(f, a, b; nscan = 25, tol = 1e-11)
    xs = range(a, b; length = nscan)
    fs = f.(xs)
    i = argmin(fs)
    lo, hi = xs[max(i - 1, 1)], xs[min(i + 1, nscan)]
    φ = (sqrt(5) - 1) / 2
    x1, x2 = hi - φ * (hi - lo), lo + φ * (hi - lo)
    f1, f2 = f(x1), f(x2)
    while hi - lo > tol
        if f1 < f2
            hi, x2, f2 = x2, x1, f1
            x1 = hi - φ * (hi - lo)
            f1 = f(x1)
        else
            lo, x1, f1 = x1, x2, f2
            x2 = lo + φ * (hi - lo)
            f2 = f(x2)
        end
    end
    E = (lo + hi) / 2
    (; E, edge = i == 1 || i == nscan)
end
# R(E)² is smooth with a quadratic minimum, so golden section on R locates E* only to about
# √eps relative to the width of the minimum; that is far below the errors found here.
function solve(p::Problem; kw...)
    m = argmin_scan(E -> residual(p, E; kw...), minimum(p.Es), maximum(p.Es))
    f = lsq(at(p, m.E)...; kw...)
    (;
        E = m.E,
        edge = m.edge,
        res = Float64(f.res),
        a21 = Float64(f.c[2] / f.c[1]),
        c = f.c,
        rank = f.rank,
    )
end

loadshell(tag) = deserialize(joinpath(cachedir(), tag * ".jls"))
