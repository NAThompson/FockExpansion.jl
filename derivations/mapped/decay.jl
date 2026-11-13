# Constants and energy from the decay of the map-B coefficients alone (no shell, no outer
# solver).
#
# Data: coeffs.jl, plain coefficients u_n of every column of the inner family at the angular
# nodes, at three energies. For a node with direction φ the dressed coefficients are
#   b = e^{sc} · u ⊛ exp(2sc x/(1 - x)),      g = e^{sρ}Ψ = Σ b_n x^n,
# with s = 0, a constant, or the direction-dependent s(φ) = κ₁ cos φ + Z sin φ (κ₁ at the
# nominal energy E_c; a fixed number, not fitted). Optionally also the power: b ⊛ (1 - x)^γ,
# so that g = e^{sρ}(1 - x)^γ Ψ; γ = (Z - 1)/κ₁ - 1 makes g tend to a constant on every ray.
#
# Condition: the coefficients of the physical solution stay bounded (g is analytic and of
# power growth in Re ρ > 0), while every other regular solution has coefficients growing
# like exp(2√(2c(s + q)n)). So, with rows (node i, n ∈ window) weighted by √W_i,
#   R(E) = min_a ‖b₀(E) + Σ_j a_j b_j(E)‖,       E* = argmin_E R(E).
# The E dependence between the three energies of a stage is the quadratic interpolant of the
# coefficient matrices; the stages are nested (window 4e-3, then narrower around the previous
# E*), so the interpolation error is measured by the change from stage to stage.
include("mapped.jl")
using GenericLinearAlgebra

const EC = -2.9037
const GAMMA = (ZN - 1) / kappa1(EC) - 1
loadstage(tag) = deserialize(joinpath(cachedir(), "mapped_" * tag * ".jls"))
sdir(φ; E = EC) = kappa1(E) * cos(φ) + ZN * sin(φ)
function svalues(d, mode)
    mode == :zero && return zeros(length(d.φ))
    mode == :k1 && return fill(kappa1(EC), length(d.φ))
    mode == :dir && return sdir.(d.φ)
    mode isa Real && return fill(Float64(mode), length(d.φ))
    error("s mode $mode")
end

# Dressed coefficient matrices M_j (rows × (1 + constants)) at the three energies.
function dressed(
    d,
    K,
    ic;
    s = :dir,
    γ = 0.0,
    win = 20:30,
    kfree = d.kfree,
    nodes = eachindex(d.φ),
)
    T = Double64
    c = T(d.cs[ic])
    sv = svalues(d, s)
    cols = vcat(1, [j + 1 for (j, f) in enumerate(d.frees) if f[1] <= kfree])
    N = maximum(win)
    Ms = map(eachindex(d.Es)) do iE
        U = d.U[(iE, K, ic)]
        M = zeros(T, length(nodes) * length(win), length(cols))
        for (q, i) in enumerate(nodes)
            f = exp(T(sv[i]) * c) .* exp_series(2 * T(sv[i]) * c, N)
            iszero(γ) || (f = smul(f, pow_series(T(γ), N)))
            w = sqrt(T(d.W[i]))
            for (jc, col) in enumerate(cols), (r, n) in enumerate(win)
                acc = zero(T)
                @inbounds for l = 0:n
                    acc += U[i, l+1, col] * f[n-l+1]
                end
                M[(q-1)*length(win)+r, jc] = w * acc
            end
        end
        M
    end
    Ms, cols
end
lagrange3(Es, E) = [
    prod((E - Es[j]) / (Es[i] - Es[j]) for j in eachindex(Es) if j != i) for
    i in eachindex(Es)
]
# min_a ‖M[:, 1] + M[:, 2:end] a‖ with column scaling
function lsq(M::Matrix{T}) where {T}
    sc = [norm(view(M, :, j)) for j = 2:size(M, 2)]
    A = M[:, 2:end] ./ sc'
    F = qr(A)
    y = F \ (-M[:, 1])
    r = M[:, 1] + A * y
    (; R = norm(r), a = y ./ sc, sc, Rfac = abs.(diag(F.R)))
end
struct Family{T}
    Es::Vector{T}
    Q::Vector{Matrix{T}}        # compressed matrices (same least-squares problems)
end
function Family(Es, Ms::Vector{Matrix{T}}) where {T}
    F = qr(reduce(hcat, Ms))
    Rm = Matrix(F.R)
    nc = size(Ms[1], 2)
    Family{T}(T.(Es), [Rm[:, ((j-1)*nc+1):(j*nc)] for j in eachindex(Ms)])
end
at(f::Family{T}, E) where {T} =
    (ℓ = lagrange3(f.Es, T(E)); sum(ℓ[i] * f.Q[i] for i in eachindex(ℓ)))
Rof(f::Family, E) = lsq(at(f, E)).R
# coarse scan first (R has one minimum, but make sure the bracket holds it)
function solveE(f::Family{T}; pad = 0.5) where {T}
    lo, hi = extrema(f.Es)
    w = hi - lo
    grid = range(lo - pad * w, hi + pad * w; length = 41)
    Rs = [Rof(f, E) for E in grid]
    i = argmin(Rs)
    a, b = grid[max(i - 1, 1)], grid[min(i + 1, end)]
    for _ = 1:200
        m1, m2 = a + (b - a) * T(0.382), a + (b - a) * T(0.618)
        Rof(f, m1) < Rof(f, m2) ? (b = m2) : (a = m1)
        b - a < 1e-26 && break
    end
    E = (a + b) / 2
    sol = lsq(at(f, E))
    # sensitivity: R² = R₀² + S²(E - E₀)² near the minimum
    h = w / 2
    S = sqrt(max((Rof(f, E + h)^2 + Rof(f, E - h)^2 - 2 * sol.R^2) / (2 * h^2), zero(T)))
    (; E, sol, R = sol.R, S, edge = (i == 1 || i == length(grid)))
end
function decay_fit(
    d;
    K = maximum(d.Ks),
    ic = 2,
    s = :dir,
    γ = 0.0,
    win = 20:30,
    kfree = d.kfree,
    nodes = eachindex(d.φ),
)
    Ms, cols = dressed(d, K, ic; s, γ, win, kfree, nodes)
    f = Family(d.Es, Ms)
    r = solveE(f)
    (; r..., cols, frees = d.frees[cols[2:end] .- 1], fam = f)
end

matched(L = 40) =
    deserialize(joinpath(@__DIR__, "..", "local_energy", "data", "match_L$L.jls"))[1]
