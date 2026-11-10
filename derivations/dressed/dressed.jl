# Dressed Fock chain: Ψ = exp(-ρ s(Ω)) Φ, Φ = Σ ρ^k log^p(ρ) φ_kp(Ω).
# s is a grid function (a constant κ is the special case s = fill(κ, n, n)). With S = ρ s,
#   ΔΦ - 2∇S·∇Φ + (|∇S|² - ΔS)Φ - (2V/ρ)Φ + 2EΦ = 0,
# and with ∇_Ω a·∇_Ω b = [aΛ²b + bΛ²a - Λ²(ab)]/2 the recurrence is
#   (Λ² - k(k+4))φ_kp = 2(k+2)(p+1)φ_k,p+1 + (p+1)(p+2)φ_k,p+2 - 2Vφ_k-1,p + 2Eφ_k-2,p
#       - 2s[(k-1)φ_k-1,p + (p+1)φ_k-1,p+1] + Λ²(sφ_k-1,p) - sΛ²φ_k-1,p - 5sφ_k-1,p
#       + (s² + sΛ²s - Λ²(s²)/2)φ_k-2,p.
# Everything that involves s acts on lower orders, so the Sylvester solve of
# ../k4/fock_spectral.jl is reused unchanged.
include("../k4/fock_spectral_cheb.jl")

# w·Λ²f on the grid: the chain's separated form is (L_X - L_Y)f = -(w/16)Λ²f.
struct WLam{T}
    LX::Matrix{T}
    LY::Matrix{T}
end
function WLam(g::SGrid{T}) where {T}
    DX = (2 / T(π)) * g.D
    LX = Diagonal(cos.(g.X)) * DX^2 - Diagonal(sin.(g.X)) * DX
    LY = Diagonal(cos.(g.Y)) * DX^2 - Diagonal(sin.(g.Y)) * DX
    WLam{T}(Matrix(LX), Matrix(LY))
end
wlam(L::WLam, f) = -16 * (L.LX * f - f * L.LY')

# w·V: nuclear attraction, plus the electron repulsion unless vee = false (toy model).
function wpot(g::SGrid{T}, Z; vee = true) where {T}
    wV = -4T(Z) * sin.(g.β) .* (cos.(g.α ./ 2) + sin.(g.α ./ 2))
    vee && (wV += 2sqrt(T(2)) * sin.(g.α) .* cos.(g.β ./ 2))
    wV
end
sigma(g::SGrid) = cos.(g.α ./ 2) + sin.(g.α ./ 2)
xi(g::SGrid{T}) where {T} = sqrt(T(2)) * sin.(g.β ./ 2)

# Per-order operators, cached so that many runs (one per free constant) share them.
function ops!(cache, g::SGrid, k)
    get!(cache, k) do
        (SOps(g, k * (k + 4)), HBasis(g, k))
    end
end

# `s`: grid function or a number κ. `psi00 = 0` with one free constant set gives the pure
# response to that constant. `free[(k, l)]` is the coefficient of Y_kl in φ_k0.
function dfock(
    g::SGrid{T};
    Z,
    E,
    kmax,
    s = 0,
    free = Dict{Tuple{Int,Int},Any}(),
    vee = true,
    psi00 = 1,
    cache = Dict{Int,Any}(),
) where {T}
    Z = T(Z)
    E = T(E)
    s = s isa Number ? fill(T(s), g.n, g.n) : s
    plain = iszero(s)
    L = WLam(g)
    wV = wpot(g, Z; vee)
    q = g.w .* s .^ 2 + s .* wlam(L, s) - wlam(L, s .^ 2) / 2
    φ = Dict{Tuple{Int,Int},Matrix{T}}((0, 0) => fill(T(psi00), g.n, g.n))
    zero_ = zeros(T, g.n, g.n)
    get0(k, p) = get(φ, (k, p), zero_)
    for k = 1:kmax
        o, hb = ops!(cache, g, k)
        for p = (k÷2):-1:0
            a = get0(k - 1, p)
            lower = g.w .* (p + 1) * (p + 2) .* get0(k, p + 2) - 2wV .* a
            lower += (2E * g.w + q) .* get0(k - 2, p)
            if !plain
                lower -= 2g.w .* s .* ((k - 1) * a + (p + 1) * get0(k - 1, p + 1))
                lower += wlam(L, s .* a) - s .* wlam(L, a) - 5g.w .* s .* a
            end
            wh(φk1) = 2(k + 2) * (p + 1) * g.w .* φk1 + lower
            if iseven(k) && p < k ÷ 2 && haskey(φ, (k, p + 1))
                cc = -hcoef(hb, wh(get0(k, p + 1)), 1 ./ g.w) ./ (2(k + 2) * (p + 1))
                φ[(k, p+1)] += hcombo(hb, cc)
            end
            φkp = ssolve(g, o, wh(get0(k, p + 1)), hb)
            if iseven(k) && p == 0
                φkp += sum(T(get(free, (k, l), 0)) * hb.H[l+1] for l = 0:k÷2)
            end
            φ[(k, p)] = φkp
        end
    end
    φ
end

# Series of exp(ρ s)·Ψ: φ_kp = Σ_j s^j/j! ψ_k-j,p (pointwise in Ω; s may be an array or number).
function cauchy(ψ::Dict{Tuple{Int,Int},A}, s, K) where {A}
    φ = Dict{Tuple{Int,Int},A}()
    for k = 0:K, p = 0:k÷2
        acc = zero(ψ[(0, 0)])
        e = one.(acc)
        for j = 0:k
            haskey(ψ, (k - j, p)) && (acc += e .* ψ[(k-j, p)])
            e = e .* s ./ (j + 1)
        end
        φ[(k, p)] = acc
    end
    φ
end

# Harmonic (free-constant) content of a series: coefficients of Y_kl in φ_k0, even k.
function harmonic_constants(g::SGrid, φ, K; cache = Dict{Int,Any}())
    free = Dict{Tuple{Int,Int},Any}()
    for k = 2:2:K
        _, hb = ops!(cache, g, k)
        c = hcoef(hb, φ[(k, 0)])
        for l = 0:k÷2
            free[(k, l)] = c[l+1]
        end
    end
    free
end
