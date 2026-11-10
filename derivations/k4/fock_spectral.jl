# Symmetric spectral solution of the Fock hierarchy (replaces fock_spectral_cheb.jl; same
# SGrid, sfock, interp, HBasis interface).
#
# (Λ² - k(k+4))ψ = h is the Sylvester equation (M_X - M_Y)ψ = -(cos X - cos Y)h/16 with
# M_X = ∂_X cos X ∂_X + μ cos X, μ = k(k+4)/16. What is used here:
#
#  * M_X is self-adjoint in L²(dX). In the orthonormal Legendre basis of x = 2X/π it is
#    the symmetric matrix A = -K + μC, with K and C independent of k. Nodal values at the
#    n Gauss-Legendre nodes and modal coefficients are related by an orthogonal matrix, so
#    the eigenvector matrix is orthogonal and no inverse is needed.
#  * Y = X + π on the grid and cos(X + π) = -cos X, so M_Y = -M_X: one eigenproblem.
#  * M_X commutes with X → -X: two eigenproblems of size n/2, and every transform splits
#    into parity blocks.
#  * For k = 2m the trigonometric polynomials span{e^{iνX}, ν = -m/2, ..., m/2} are
#    invariant under M_X. On them M_X is tridiagonal with zero diagonal and off-diagonal
#    elements i(m+1-i)/2, i = 1..m. Its m+1 eigenvalues τ are the m+1 largest eigenvalues
#    of M_X and are symmetric about 0; the resonant pairs are (r, m+2-r) in decreasing
#    order, and the products v_r(X) v_{m+2-r}(Y-π) span the S-state harmonics. They are
#    orthogonal in the S³ measure, so all harmonic projections are done in the eigenbasis.
using LinearAlgebra, Printf

struct SGrid{T}
    n::Int
    X::Vector{T}
    Y::Vector{T}
    α::Matrix{T}
    β::Matrix{T}
    w::Matrix{T}
    W::Matrix{T}
    x::Vector{T}                # Gauss-Legendre nodes, decreasing
    bw::Vector{T}               # barycentric weights
    cosX::Vector{T}
    QL::NTuple{2,Matrix{T}}     # w_j P̃_a(x_j), parity blocks (even a, odd a), rows j ≤ n/2
    QR::NTuple{2,Matrix{T}}     # P̃_a(x_j); 2 QL'QR = 1 (the middle row of odd n counted once)
    K::NTuple{2,Matrix{T}}      # ∫ cos X φ_a' φ_b' dX
    C::NTuple{2,Matrix{T}}      # ∫ cos X φ_a φ_b dX
end

roundto(::Type{T}, x) where {T} = T(x)
roundto(::Type{BigFloat}, x) = BigFloat(x; precision = precision(BigFloat))

# Legendre P_n and P_n' at x.
function legendre_pd(n, x)
    p0 = one(x)
    p1 = x
    d0 = zero(x)
    d1 = one(x)
    for a = 1:(n-1)
        p2 = ((2a + 1) * x * p1 - a * p0) / (a + 1)
        d2 = d0 + (2a + 1) * p1
        p0, p1 = p1, p2
        d0, d1 = d1, d2
    end
    p1, d1
end

# Gauss-Legendre nodes (decreasing) and weights in the current BigFloat precision.
function gauss_legendre(n)
    x = Vector{BigFloat}(undef, n)
    w = Vector{BigFloat}(undef, n)
    for j = 1:cld(n, 2)
        t = BigFloat(cos(π * (j - 0.25) / (n + 0.5)))
        for _ = 1:200
            p, d = legendre_pd(n, t)
            dt = p / d
            t -= dt
            abs(dt) < 8 * eps(BigFloat) && break
        end
        isodd(n) && j == cld(n, 2) && (t = zero(t))
        _, d = legendre_pd(n, t)
        x[j] = t
        w[j] = 2 / ((1 - t^2) * d^2)
        x[n+1-j] = -t
        w[n+1-j] = w[j]
    end
    x, w
end

# Orthonormal Legendre functions P̃_a = √(a + 1/2) P_a, a = 0..n-1, and derivatives at x.
function legendre_table(x::Vector{BigFloat}, n)
    P = zeros(BigFloat, length(x), n)
    D = zeros(BigFloat, length(x), n)
    P[:, 1] .= 1
    if n > 1
        P[:, 2] .= x
        D[:, 2] .= 1
    end
    for a = 1:(n-2)
        P[:, a+2] .= ((2a + 1) .* x .* P[:, a+1] .- a .* P[:, a]) ./ (a + 1)
        D[:, a+2] .= D[:, a] .+ (2a + 1) .* P[:, a+1]
    end
    for a = 0:(n-1)
        s = sqrt(BigFloat(2a + 1) / 2)
        P[:, a+1] .*= s
        D[:, a+1] .*= s
    end
    P, D
end

# The grid is set up once in BigFloat at twice the working precision and then rounded, so
# that the orthogonal matrix and the graded matrices K, C are correct to the last bit.
# `nq` is the number of quadrature nodes for K and C (nq = n would be the DVR).
function SGrid(::Type{T}, n; nq = 2n) where {T}
    blocks = (1:2:n, 2:2:n)
    nh = n ÷ 2
    rows = (1:cld(n, 2), 1:nh)
    big = setprecision(BigFloat, 2 * precision(T) + 64) do
        x, wt = gauss_legendre(n)
        P, _ = legendre_table(x, n)
        y, ω = nq == n ? (x, wt) : gauss_legendre(nq)
        Py, Dy = legendre_table(y, n)
        # the integrands are even: half of the nodes, the middle one of odd nq counted once
        h = 1:cld(nq, 2)
        cy = [
            (isodd(nq) && q == h[end] ? 1 : 2) * ω[q] * cos(BigFloat(π) * y[q] / 2)
            for q in h
        ]
        K = map(
            b -> (2 / BigFloat(π))^2 .* (permutedims(Dy[h, b]) * (cy .* Dy[h, b])),
            blocks,
        )
        C = map(b -> permutedims(Py[h, b]) * (cy .* Py[h, b]), blocks)
        QL = map((r, b) -> wt[r] .* P[r, b], rows, blocks)
        QR = map((r, b) -> P[r, b], rows, blocks)
        bw = [(-1)^j * sqrt((1 - x[j]^2) * wt[j]) for j = 1:n]
        (; x, wt, cosX = cos.(BigFloat(π) .* x ./ 2), bw, K, C, QL, QR)
    end
    r(v) = roundto.(T, v)
    P = T(π)
    x = r(big.x)
    cosX = r(big.cosX)
    X = P / 2 .* x
    Y = P .+ X
    α = [(X[i] + Y[j]) / 2 for i = 1:n, j = 1:n]
    β = [(Y[j] - X[i]) / 2 for i = 1:n, j = 1:n]
    # cos X - cos Y = 2 sin α sin β, a sum of positive terms on this grid
    w = [cosX[i] + cosX[j] for i = 1:n, j = 1:n]
    q = P / 2 .* r(big.wt)
    W = [w[i, j] * q[i] * q[j] for i = 1:n, j = 1:n]
    SGrid{T}(
        n,
        X,
        Y,
        α,
        β,
        w,
        W,
        x,
        r(big.bw),
        cosX,
        map(r, big.QL),
        map(r, big.QR),
        map(r, big.K),
        map(r, big.C),
    )
end

# Eigenpairs of a symmetric matrix, eigenvalues decreasing: LAPACK in Float64, then the
# Ogita-Aishima iteration in the working precision. It needs matrix products only and
# converges quadratically; the returned vectors are orthonormal to roundoff. One step is
# also taken in Float64, where it improves the LAPACK vectors (measured: 1e-12 → 4e-15 in
# ψ_kp at n = 128).
function symeigen(A::Matrix{T}) where {T}
    e = eigen(Symmetric(Float64.(A)))
    X = T.(e.vectors[:, end:-1:1])
    n = size(A, 1)
    for it = 1:12
        Xt = permutedims(X)
        S = Xt * (A * X)
        G = Xt * X
        λ = [S[i, i] / G[i, i] for i = 1:n]
        E = [
            i == j ? (1 - G[i, i]) / 2 : (S[i, j] - λ[j] * G[i, j]) / (λ[j] - λ[i]) for
            i = 1:n, j = 1:n
        ]
        X += X * E
        ε = maximum(abs, E)
        ε^2 < eps(T) && break
        it == 12 && @warn "symeigen: correction $(Float64(ε)) after 12 steps"
    end
    AX = A * X
    λ = [dot(view(X, :, i), view(AX, :, i)) / sum(abs2, view(X, :, i)) for i = 1:n]
    λ, X
end

struct SOps{T}
    λ::NTuple{2,Vector{T}}      # eigenvalues of M_X by parity, decreasing; those of M_Y are -λ
    VL::NTuple{2,Matrix{T}}     # folded grid values → eigen-coefficients (transposed)
    VR::NTuple{2,Matrix{T}}     # eigen-coefficients → grid values
    VLt::NTuple{2,Matrix{T}}    # transposes, stored: generic products with lazy adjoints
    VRt::NTuple{2,Matrix{T}}    # take a slow path (10 times slower in Double64)
    res::Vector{NTuple{4,Int}}  # resonant pairs (parity, index) in X and in Y
    crow::Vector{NTuple{2,Vector{T}}} # rows of cos X in the eigenbasis for both members
    gram::Vector{T}             # ⟨h_r, (cos X - cos Y) h_r⟩ of the resonant products h_r
    resgap::T                   # largest |λ_r - λ^Y_r'| over the resonant pairs
    gap::T                      # smallest non-resonant |λ_i - λ^Y_j|
end

# Exact resonant eigenvalues for k = 2m, decreasing.
function resonant_eigenvalues(m)
    m == 0 && return [0.0]
    reverse(eigvals(SymTridiagonal(zeros(m + 1), [i * (m + 1 - i) / 2 for i = 1:m])))
end

function SOps(g::SGrid{T}, c) where {T}
    k = round(Int, sqrt(c + 4)) - 2
    nres = (k * (k + 4) == c && iseven(k)) ? k ÷ 2 + 1 : 0
    nres <= g.n || error("k = $k: more harmonics than grid points (n = $(g.n))")
    μ = T(c) / 16
    eig = map((K, C) -> symeigen(μ .* C .- K), g.K, g.C)
    λ = map(first, eig)
    VL = map((Q, e) -> Q * e[2], g.QL, eig)
    VR = map((Q, e) -> Q * e[2], g.QR, eig)
    # decreasing order over both parities
    tags = [(s, i) for s = 1:2 for i in eachindex(λ[s])]
    sort!(tags; by = t -> λ[t[1]][t[2]], rev = true)
    res = [(tags[r]..., tags[nres+1-r]...) for r = 1:nres]
    if nres > 0
        τ = resonant_eigenvalues(k ÷ 2)
        dev = maximum(abs(Float64(λ[tags[r][1]][tags[r][2]]) - τ[r]) for r = 1:nres)
        dev < 1e-4 * (1 + τ[1]) || error(
            "k = $k: the grid (n = $(g.n)) does not resolve the harmonics, eigenvalue error $dev",
        )
    end
    # quadrature weight of the folded rows: 2, and 1 for the middle node of odd n
    fw(s) = [(isodd(g.n) && j == cld(g.n, 2)) ? one(T) : T(2) for j in axes(VL[s], 1)]
    VLt = map(permutedims, VL)
    VRt = map(permutedims, VR)
    crow1(s, i) = VRt[s] * (fw(s) .* g.cosX[axes(VL[s], 1)] .* VL[s][:, i])
    crow = [(crow1(s, i), crow1(t, j)) for (s, i, t, j) in res]
    gram = T[crow[r][1][res[r][2]] + crow[r][2][res[r][4]] for r = 1:nres]
    resgap = nres == 0 ? zero(T) : maximum(abs(λ[s][i] + λ[t][j]) for (s, i, t, j) in res)
    gap = T(Inf)
    for s = 1:2, t = 1:2, i in eachindex(λ[s]), j in eachindex(λ[t])
        (s, i, t, j) in res && continue
        gap = min(gap, abs(λ[s][i] + λ[t][j]))
    end
    resgap < gap / 1000 ||
        error("k = $k: resonant pairs not separated, $(Float64(resgap)) vs $(Float64(gap))")
    SOps{T}(λ, VL, VR, VLt, VRt, res, crow, gram, resgap, gap)
end

# Parity blocks (even, odd) in the row index: R_j ± R_{n+1-j}, j ≤ n/2.
function foldrows(R::AbstractMatrix)
    n = size(R, 1)
    nh = n ÷ 2
    top = R[1:nh, :]
    bot = R[n:-1:(n-nh+1), :]
    plus = top + bot
    isodd(n) && (plus = vcat(plus, R[(nh+1):(nh+1), :]))
    plus, top - bot
end
function unfoldrows(plus::AbstractMatrix{T}, minus) where {T}
    nh = size(minus, 1)
    n = size(plus, 1) + nh
    R = Matrix{T}(undef, n, size(plus, 2))
    R[1:nh, :] .= view(plus, 1:nh, :) .+ minus
    R[n:-1:(n-nh+1), :] .= view(plus, 1:nh, :) .- minus
    isodd(n) && (R[nh+1, :] .= view(plus, nh + 1, :))
    R
end
fold(R) = map(B -> map(permutedims, foldrows(permutedims(B))), foldrows(R))
unfold(B) = unfoldrows(
    map(b -> permutedims(unfoldrows(permutedims(b[1]), permutedims(b[2]))), B)...,
)
# Grid values ↔ coefficients in the eigenbasis v_i(X) v_j(Y - π), as 2×2 parity blocks.
function toeigen(o::SOps, R)
    B = fold(R)
    ntuple(s -> ntuple(t -> o.VLt[s] * B[s][t] * o.VL[t], 2), 2)
end
fromeigen(o::SOps, F) = unfold(ntuple(s -> ntuple(t -> o.VR[s] * F[s][t] * o.VRt[t], 2), 2))
# Σ_r a_r h_r on the grid, h_r the resonant products.
function hcombo(o::SOps{T}, a) where {T}
    unfold(
        ntuple(2) do s
            ntuple(2) do t
                rs = [r for r in eachindex(o.res) if o.res[r][1] == s && o.res[r][3] == t]
                (o.VR[s][:, [o.res[r][2] for r in rs]] .* a[rs]') * o.VRt[t][[o.res[r][4] for r in rs], :]
            end
        end,
    )
end
# Solve for the eigen-coefficients Rt of the right-hand side: divide by λ_i + λ_j, and fix
# the resonant coefficients so that the result is orthogonal to the harmonics on S³.
function ssolve(o::SOps{T}, Rt) where {T}
    F = ntuple(s -> ntuple(t -> Rt[s][t] ./ (o.λ[s] .+ o.λ[t]'), 2), 2)
    for (s, i, t, j) in o.res
        F[s][t][i, j] = 0
    end
    b = [
        dot(o.crow[r][1], view(F[s][t], :, j)) + dot(view(F[s][t], i, :), o.crow[r][2])
        for (r, (s, i, t, j)) in enumerate(o.res)
    ]
    for (r, (s, i, t, j)) in enumerate(o.res)
        F[s][t][i, j] = -b[r] / o.gram[r]
    end
    fromeigen(o, F)
end

# The S-state harmonics C_m^{(l+1)}(cos α) sin^l α P_l(cos θ), l = 0..k/2, on the grid.
function sharmonics(g::SGrid{T}, k) where {T}
    x1 = cos.(g.α)
    x2 = cos.(g.β)
    s2 = 1 .- x1 .^ 2
    H = Matrix{T}[]
    for l = 0:(k÷2)
        m = k ÷ 2 - l
        C0 = ones(T, size(x1))
        C1 = 2(l + 1) * x1
        Cm = m == 0 ? C0 : C1
        for j = 2:m
            Cn = (2(j + l) * x1 .* C1 - (j + 2l) * C0) / j
            C0, C1 = C1, Cn
            Cm = Cn
        end
        # sin^l α P_l(cos θ) = Q_l(x2, s2): (j+1)Q_{j+1} = (2j+1)x2 Q_j - j s2 Q_{j-1}
        Q0 = ones(T, size(x1))
        Q1 = x2
        Pl = l == 0 ? Q0 : x2
        for j = 1:(l-1)
            Qn = ((2j + 1) * x2 .* Q1 - j * s2 .* Q0) / (j + 1)
            Q0, Q1 = Q1, Qn
            Pl = Qn
        end
        push!(H, Cm .* Pl)
    end
    H
end
sip(g, f, h) = sum(g.W .* f .* h)
# Coefficients of a grid function in the harmonics Y_kl (not used by the chain itself).
struct HBasis{T}
    H::Vector{Matrix{T}}
    Hm::Matrix{T}
    WHm::Matrix{T}
    G::LU{T,Matrix{T},Vector{Int}}
end
function HBasis(g::SGrid{T}, k) where {T}
    H = iseven(k) ? sharmonics(g, k) : Matrix{T}[]
    Hm = isempty(H) ? zeros(T, g.n^2, 0) : reduce(hcat, vec.(H))
    WHm = vec(g.W) .* Hm
    HBasis{T}(H, Hm, WHm, lu(Hm' * WHm))
end
Base.isempty(hb::HBasis) = isempty(hb.H)
hcoef(hb::HBasis, f, u = nothing) =
    hb.G \ (hb.WHm' * (u === nothing ? vec(f) : vec(f) .* vec(u)))
hcombo(hb::HBasis, c) = reshape(hb.Hm * c, size(hb.H[1]))

# `onk(k, ψ, seconds)` is called after each order; with `keep = 2` only the two latest orders
# (all the recurrence needs) are kept, for long runs.
function sfock(
    g::SGrid{T};
    Z,
    E,
    kmax,
    free = Dict{Tuple{Int,Int},Any}(),
    keep = typemax(Int),
    onk = nothing,
) where {T}
    Z, E = T(Z), T(E)
    wV =
        2sqrt(T(2)) * sin.(g.α) .* cos.(g.β ./ 2) -
        4Z * sin.(g.β) .* (cos.(g.α ./ 2) + sin.(g.α ./ 2))
    ψ = Dict{Tuple{Int,Int},Matrix{T}}((0, 0) => ones(T, g.n, g.n))
    get0(k, p) = get(ψ, (k, p), zeros(T, g.n, g.n))
    for k = 1:kmax
        t0 = time()
        o = SOps(g, k * (k + 4))
        for p = (k÷2):-1:0
            wh =
                g.w .* (
                    2(k + 2) * (p + 1) * get0(k, p + 1) +
                    (p + 1) * (p + 2) * get0(k, p + 2) +
                    2E * get0(k - 2, p)
                ) - 2wV .* get0(k - 1, p)
            Rt = toeigen(o, wh ./ (-16))
            if iseven(k) && p < k ÷ 2
                # Solvability: the harmonic part a_r h_r of ψ_k,p+1 changes the resonant
                # coefficient of the right-hand side by -κ a_r gram_r.
                κ = T((k + 2) * (p + 1)) / 8
                a = [
                    Rt[s][t][i, j] / (κ * o.gram[r]) for
                    (r, (s, i, t, j)) in enumerate(o.res)
                ]
                ψ[(k, p + 1)] += hcombo(o, a)
                for (r, (s, i, t, j)) in enumerate(o.res)
                    Rt[s][t][:, j] .-= (κ * a[r]) .* o.crow[r][1]
                    Rt[s][t][i, :] .-= (κ * a[r]) .* o.crow[r][2]
                end
            end
            ψkp = ssolve(o, Rt)
            if iseven(k) && p == 0 && any(haskey(free, (k, l)) for l = 0:(k÷2))
                H = sharmonics(g, k)
                ψkp += sum(T(get(free, (k, l), 0)) * H[l+1] for l = 0:(k÷2))
            end
            ψ[(k, p)] = ψkp
        end
        onk === nothing || onk(k, ψ, time() - t0)
        for kk in collect(keys(ψ))
            kk[1] <= k - keep && delete!(ψ, kk)
        end
    end
    ψ
end

# (X, Y) = (α - β, α + β) with β = acos(sin α cos θ) taken from atan, with 1 ∓ sin α cos θ
# formed without cancellation (as `geometry` in src/FockExpansion.jl), so that β keeps its
# relative accuracy at the coalescences β → 0, π.
function xy(α::T, θ::T) where {T}
    s = sin(α)
    q = sin(T(π) / 4 - α / 2)
    omv = 2q^2 + 2s * sin(θ / 2)^2
    opv = 2q^2 + 2s * cos(θ / 2)^2
    β = 2atan(sqrt(omv), sqrt(opv))
    α - β, α + β
end
# Barycentric interpolation of a grid function at (α, θ).
function interp(g::SGrid{T}, F, α, θ) where {T}
    X, Y = xy(T(α), T(θ))
    ax = baryrow(g, 2X / T(π))
    ay = baryrow(g, 2(Y - T(π)) / T(π))
    ax' * F * ay
end
function baryrow(g::SGrid{T}, t) where {T}
    d = t .- g.x
    j = findfirst(iszero, d)
    j === nothing || return [T(i == j) for i = 1:g.n]
    a = g.bw ./ d
    a ./ sum(a)
end
