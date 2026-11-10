# Shared by fits.jl and cancel.jl: the sampled plain responses (responses.jl), the Hylleraas
# reference, the list of dressing exponents s(Ω), and series evaluation at the sample angles.
using DoubleFloats, Serialization, LinearAlgebra, Printf
include("../radius/hylleraas.jl")
const T = Double64
setprecision(BigFloat, 320)
const Zn = 2
const κ1 = 1.3444   # √(2(E_He⁺ - E)), decay rate along the valleys

σf(α, θ) = cos(α / 2) + sin(α / 2)
ξf(α, θ) = sqrt(1 - sin(α) * cos(θ))
# (label, s(α, θ)); the last one has a kink at r1 = r2 and exists only as a product
const ARMS = Any[
    ("plain", (α, θ) -> zero(α)),
    ("κ=1.0", (α, θ) -> one(α)),
    ("κ=1.344", (α, θ) -> T(κ1) * one(α)),
    ("κ=1.7", (α, θ) -> T(1.7) * one(α)),
    ("κ=2.0", (α, θ) -> 2 * one(α)),
    ("κ=2.41", (α, θ) -> T(2.41) * one(α)),
    ("κ=3.0", (α, θ) -> 3 * one(α)),
    ("s=-ψ10", (α, θ) -> Zn * σf(α, θ) - ξf(α, θ) / 2),
    ("s=Zσ", (α, θ) -> Zn * σf(α, θ)),
    ("s=2.465σ-1.121", (α, θ) -> T(2.465) * σf(α, θ) - T(1.121)),
    ("s=0.75(-ψ10)", (α, θ) -> (Zn * σf(α, θ) - ξf(α, θ) / 2) * 3 / 4),
    ("s=Zr<+κ1r> (kink)", (α, θ) -> Zn * min(cos(α / 2), sin(α / 2)) + T(κ1) * max(cos(α / 2), sin(α / 2))),
]

# Reference values relative to the function's own sign at a fixed point.
function load_reference(file)
    h = deserialize(file)
    sgn = sign(hyl_eval(h, big(0.5), big(0.5), big(0.0)))
    (ρ, α, θ) -> T(sgn * hyl_eval(h, big(ρ) * cos(big(α) / 2), big(ρ) * sin(big(α) / 2), cos(big(θ))))
end
function reference_table(href, ρs, angs)
    R = Matrix{T}(undef, length(angs), length(ρs))
    Threads.@threads for c in CartesianIndices(R)
        R[c] = href(ρs[c[2]], angs[c[1]]...)
    end
    R
end

# φ_kp = Σ_j s^j/j! ψ_k-j,p, pointwise over the sample angles (rows); columns are functions.
function cauchy_rows(ψ::Dict, s::Vector, K)
    kps = [(k, p) for k = 0:K for p = 0:k÷2]
    out = Vector{Any}(undef, length(kps))
    Threads.@threads for i in eachindex(kps)
        k, p = kps[i]
        acc = zero(ψ[(0, 0)])
        e = one.(s)
        for j = 0:k
            haskey(ψ, (k - j, p)) && (acc .+= e .* ψ[(k-j, p)])
            e = e .* s ./ (j + 1)
        end
        out[i] = acc
    end
    Dict(zip(kps, out))
end

# exp(-ρ s) Σ_{k ≤ K} ρ^k log^p(ρ) φ_kp at the given rows (angles) and columns (functions)
function series(φ::Dict, s::Vector, K, ρ, rows, cols)
    acc = zeros(T, length(rows), length(cols))
    lg = log(T(ρ))
    for k = 0:K, p = 0:k÷2
        acc .+= (T(ρ)^k * lg^p) .* view(φ[(k, p)], rows, cols)
    end
    exp.(-T(ρ) .* s[rows]) .* acc
end
