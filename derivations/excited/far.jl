# Outer solution for energies up to the He⁺(1s) threshold: the log-derivative matrix
# Y(ρ0, E) of the decaying solutions, from two zones.
#
# Far zone ρa ≤ ρ ≤ ρmax (ρmax of order 10² … 10³). The polynomial hyperangle basis of
# ../outer_cc/hscc.jl cannot follow He⁺(1s), whose width in φ is 1/(2ρ). Here the same Jacobi
# polynomials are taken in a stretched variable t,
#   φ = c (e^{σt} - 1),  c = (π/4)/(e^σ - 1),  g_k(φ) = √(dt/dφ) h_k(t),  h_k = √(2k+3) t P_k^{(0,2)}(2t - 1),
# orthonormal on [0, π/4] for every σ (σ → 0 is the basis of hscc.jl). The points cluster
# towards φ = 0 by e^σ/σ, everything stays analytic, and the boundary conditions (g(0) = 0,
# natural Neumann condition at φ = π/4) are unchanged. `mapped_system` is `HSCC.System` of
# hscc.jl with this basis (copied; only the basis functions and the quadrature variable
# differ), so `potential`, `adiabatic`, `halves` and the sectors of hscc.jl apply as they are.
#
# In the far zone only the lowest channels matter. Each constant-potential half step of the
# Magnus propagator is done in the Nc lowest eigenvectors T_s of its own sector potential
# (diabatic by sector): inside the sector y → -c + s (c - y)^{-1} s with diagonal c, s; between
# sectors y → O y Oᵀ, O = T_sᵀ T_{s+1}. All of T, O, u is independent of E. Nc = n is the
# propagation of hscc.jl exactly.
#
# Near zone ρ0 ≤ ρ ≤ ρa: the full propagation of hscc.jl in its own basis (all l up to
# l_max, where the electron-electron cusp lives). At ρa the far-zone map is projected on the
# near basis with the cross Gram matrix of the two bases (see `Junction`).
using LinearAlgebra

mapc(σ) = HSCC.φm / expm1(σ)
# g_k and dg_k/dφ at φ, k = 0..N-1.
function mbasis(N, σ, φ)
    c = mapc(σ)
    t = log1p(φ / c) / σ
    tp = 1 / (σ * (φ + c))
    P = HSCC.jacobi(N, 0, 2, 2t - 1)
    Q1 = HSCC.jacobi(N, 1, 3, 2t - 1)
    g = zeros(N)
    g1 = zeros(N)
    for k = 0:(N-1)
        nrm = sqrt(2k + 3)
        dP = k > 0 ? (k + 3) / 2 * Q1[k] : 0.0
        h = nrm * t * P[k+1]
        hp = nrm * (P[k+1] + 2t * dP)
        g[k+1] = sqrt(tp) * h
        g1[k+1] = tp^1.5 * (hp - σ * h / 2)
    end
    g, g1
end

# Quadrature in φ through Gauss-Legendre in t.
function mapquad(σ, Nq)
    xq, wq = HSCC.gl(Nq)
    t = (xq .+ 1) ./ 2
    c = mapc(σ)
    c .* expm1.(σ .* t), wq ./ 2 .* (c * σ) .* exp.(σ .* t)
end

function mapped_system(L, N, σ; Nq = 3N + 60)
    φ, w = mapquad(σ, Nq)
    G = zeros(Nq, N)
    G1 = zeros(Nq, N)
    for i = 1:Nq
        G[i, :], G1[i, :] = mbasis(N, σ, φ[i])
    end
    integ(f) = G' * (w .* f.(φ) .* G)
    Kin = G1' * (w .* G1)
    cen = integ(t -> 1 / sin(t)^2 + 1 / cos(t)^2)
    nuc = integ(t -> -HSCC.Zn / cos(t) - HSCC.Zn / sin(t))
    Iλ = [integ(t -> tan(t)^λ / cos(t)) for λ = 0:(2L)]
    xg, wg = HSCC.gl(2L + 2 + L)
    Pn = reduce(hcat, [HSCC.plegendre(L, t) for t in xg])
    Pp = reduce(hcat, [HSCC.legendre_plain(2L, t) for t in xg])
    gaunt(λ) = Pn * (wg .* Pp[λ+1, :] .* Pn')
    n = (L + 1) * N
    A = zeros(n, n)
    B = zeros(n, n)
    for l = 0:L
        r = (l*N+1):((l+1)*N)
        A[r, r] = Kin + l * (l + 1) * cen - I / 4
        B[r, r] = nuc
    end
    for λ = 0:(2L)
        Gλ = gaunt(λ)
        for l = 0:L, lp = 0:L
            abs(Gλ[l+1, lp+1]) < 1e-13 && continue
            B[(l*N+1):((l+1)*N), (lp*N+1):((lp+1)*N)] .+= Gλ[l+1, lp+1] .* Iλ[λ+1]
        end
    end
    HSCC.System(L, N, (A + A') / 2, (B + B') / 2)
end

# n_A × n_B Gram matrix between the polynomial basis (L_A, N_A) and the mapped one.
function cross_gram(sA::HSCC.System, sB::HSCC.System, σ; Nq = 4 * max(sA.N, sB.N) + 120)
    φ, w = mapquad(σ, Nq)
    GA = reduce(vcat, [HSCC.gbasis(sA.N, t)[1]' for t in φ])
    GB = reduce(vcat, [mbasis(sB.N, σ, t)[1]' for t in φ])
    C1 = GA' * (w .* GB)
    C = zeros(size(sA), size(sB))
    for l = 0:min(sA.L, sB.L)
        C[(l*sA.N+1):((l+1)*sA.N), (l*sB.N+1):((l+1)*sB.N)] = C1
    end
    C
end

# Sector table of the far zone. Half sectors are numbered inward → outward, 1 … 2(M-1).
struct Sectors
    g::Vector{Float64}
    h::Vector{Float64}               # length of each half sector
    u::Vector{Vector{Float64}}       # Nc lowest eigenvalues of each sector potential
    O::Vector{Matrix{Float64}}       # O[s] = T_sᵀ T_{s+1}
    T1::Matrix{Float64}              # vectors of the innermost half sector
end
function Sectors(s::HSCC.System, g, Nc)
    Nc = min(Nc, size(s))
    M = length(g)
    pots = Vector{Any}(undef, 2(M - 1))
    hs = zeros(2(M - 1))
    for i = 1:(M-1)
        a, b = g[i], g[i+1]
        h = b - a
        c1 = a + (0.5 - sqrt(3) / 6) * h
        c2 = a + (0.5 + sqrt(3) / 6) * h
        pots[2i-1] = (HSCC.pm / c1^2 + HSCC.qm / c2^2, HSCC.pm / c1 + HSCC.qm / c2)
        pots[2i] = (HSCC.qm / c1^2 + HSCC.pm / c2^2, HSCC.qm / c1 + HSCC.pm / c2)
        hs[2i-1] = hs[2i] = h / 2
    end
    us = Vector{Vector{Float64}}(undef, 2(M - 1))
    Ts = Vector{Matrix{Float64}}(undef, 2(M - 1))
    Threads.@threads for q in eachindex(pots)
        e = eigen(HSCC.potential(s, pots[q]...), 1:Nc)
        us[q] = e.values
        Ts[q] = e.vectors
    end
    O = [Ts[q]' * Ts[q+1] for q = 1:(2(M-1)-1)]
    Sectors(collect(g), hs, us, O, Ts[1])
end

# y(ρa, E) in the basis T1. `start` = :wkb uses -k - k'/(2k) in place of -k at ρmax.
# With `count = true` also returns the number of poles of y passed on the way in (nodes of
# the decaying solutions between ρa and ρmax, counted as sign changes of eigenvalues of
# c - y, i.e. as singularities of the sector map).
function far_y(sec::Sectors, E; start = :k)
    S = length(sec.u)
    u = sec.u[S]
    k = [sqrt(max(2(v - E), 1e-12)) for v in u]
    y = Matrix(Diagonal(-k))
    if start == :wkb && S > 1
        ρS = sec.g[end]
        # dU/dρ of the lowest channel is ≈ 1/ρ² (Coulomb tail); applied to all, harmless
        for i in eachindex(k)
            y[i, i] -= (1 / ρS^2) / (2 * k[i]^2)
        end
    end
    c = similar(u)
    sv = similar(u)
    for q = S:-1:1
        uq = sec.u[q]
        for i in eachindex(uq)
            c[i], sv[i] = HSCC.cs(2(uq[i] - E), sec.h[q])
        end
        X = (Diagonal(c) - y) \ Matrix(Diagonal(sv))
        y = Diagonal(sv) * X - Diagonal(c)
        y = (y + y') / 2
        q > 1 && (y = sec.O[q-1] * y * sec.O[q-1]'; y = (y + y') / 2)
    end
    y
end

# Carrying y from the far basis (B) into the near basis (A) at ρa: Galerkin projection of the
# far map with the cross Gram matrix C,
#   Y_A = C Y_B Cᵀ + (1 - CCᵀ)^{1/2} (-√W_A) (1 - CCᵀ)^{1/2}.
# Y_B = T1 y T1ᵀ plus -√W_B on the far channels that were not propagated. CCᵀ is 1 on the near
# functions the far basis contains and 0 on those it does not (all of l > L_B, and the
# highest polynomials near φ = π/4, where the mapped basis is coarse); these stiff directions
# get the closed-channel value -√W_A, as at the outer end of ../outer_cc. `nlost` counts the
# singular values of one l block of C below 0.99.
struct Junction
    CT::Matrix{Float64}     # C T1, n_A × Nc
    CZ::Matrix{Float64}     # C Zc, Zc: eigenvectors of the potential on the complement of T1
    ucB::Vector{Float64}
    MT::Matrix{Float64}     # (1 - CCᵀ)^{1/2} T_A, T_A: eigenvectors of the near potential at ρa
    uA::Vector{Float64}
    nlost::Int
end
function Junction(sA::HSCC.System, sB::HSCC.System, σ, sec::Sectors, ρa)
    C = cross_gram(sA, sB, σ)
    nA, nB = size(C)
    Nc = size(sec.T1, 2)
    Zc = zeros(nB, 0)
    ucB = Float64[]
    if Nc < nB
        Q0 = (qr(sec.T1).Q*Matrix(I, nB, nB))[:, (Nc+1):nB]
        e = eigen(Symmetric(Q0' * HSCC.potential(sB, 1 / ρa^2, 1 / ρa) * Q0))
        Zc, ucB = Q0 * e.vectors, e.values
    end
    p = eigen(Symmetric(I - C * C'))
    Mh = p.vectors * Diagonal(sqrt.(clamp.(p.values, 0, 1))) * p.vectors'
    eA = HSCC.adiabatic(sA, ρa)
    sv = svdvals(C[1:sA.N, 1:sB.N])
    Junction(C * sec.T1, C * Zc, ucB, Mh * eA.vectors, eA.values, count(<(0.99), sv))
end
closed(u, E) = Diagonal([-sqrt(max(2(v - E), 0.0)) for v in u])
function near_start(j::Junction, y, E)
    Y = j.CT * y * j.CT' + j.MT * closed(j.uA, E) * j.MT'
    isempty(j.ucB) || (Y += j.CZ * closed(j.ucB, E) * j.CZ')
    (Y + Y') / 2
end

# Near zone: the constant-potential half sectors of hscc.jl (`HSCC.halves`), propagated for a
# batch of energies at once. The sectors are computed once per step and shared; Y is kept in
# the eigenbasis of the current sector, so that a half step costs one solve and one change of
# basis O y Oᵀ, O = T_newᵀ T_old (hscc.jl goes back to the primitive basis after every half
# step; same result). Returns Y in the primitive basis at the grid indices `keep`.
function near_batch(s::HSCC.System, g, Ys, Es; keep = [1])
    nE = length(Es)
    ys = [copy(Y) for Y in Ys]
    kept = [Dict{Int,Matrix{Float64}}() for _ in Es]
    M = length(g)
    M in keep && foreach(q -> kept[q][M] = copy(ys[q]), 1:nE)
    Tprev = nothing
    for i = (M-1):-1:1
        inner, outer = halves2(s, g[i], g[i+1])
        h2 = (g[i+1] - g[i]) / 2
        for e in (outer, inner)
            O = Tprev === nothing ? Matrix(e.vectors') : e.vectors' * Tprev
            u = e.values
            Threads.@threads for q = 1:nE
                c = similar(u)
                sv = similar(u)
                for k in eachindex(u)
                    c[k], sv[k] = HSCC.cs(2(u[k] - Es[q]), h2)
                end
                y = O * ys[q] * O'
                X = (Diagonal(c) - (y + y') / 2) \ Matrix(Diagonal(sv))
                y = Diagonal(sv) * X - Diagonal(c)
                ys[q] = (y + y') / 2
            end
            Tprev = e.vectors
        end
        if i in keep
            Threads.@threads for q = 1:nE
                Y = Tprev * ys[q] * Tprev'
                kept[q][i] = (Y + Y') / 2
            end
        end
    end
    kept
end

# `HSCC.halves` with the two eigenproblems in parallel.
function halves2(s::HSCC.System, a, b)
    h = b - a
    c1 = a + (0.5 - sqrt(3) / 6) * h
    c2 = a + (0.5 + sqrt(3) / 6) * h
    t = Threads.@spawn eigen(
        HSCC.potential(s, HSCC.pm / c1^2 + HSCC.qm / c2^2, HSCC.pm / c1 + HSCC.qm / c2),
    )
    outer = eigen(
        HSCC.potential(s, HSCC.qm / c1^2 + HSCC.pm / c2^2, HSCC.qm / c1 + HSCC.pm / c2),
    )
    fetch(t), outer
end

# Everything of the outer side that does not depend on E.
struct Outer
    sA::HSCC.System
    sB::HSCC.System
    σ::Float64
    sec::Sectors
    junc::Junction
    gA::Vector{Float64}
    keep::Vector{Int}
    ρs::Vector{Float64}
end
function Outer(
    ρs;
    L = 16,
    N = 24,
    η = 0.02,
    ρa = 8.0,
    LB = 4,
    NB = 28,
    σ = 4.0,
    Nc = 10000,
    ηB = 0.01,
    ρmax = 400.0,
)
    sA = HSCC.System(L, N)
    sB = mapped_system(LB, NB, σ)
    sec = Sectors(sB, HSCC.grid([ρa, ρmax], ηB), Nc)
    junc = Junction(sA, sB, σ, sec, ρa)
    gA = HSCC.grid(vcat(ρs, ρa), η)
    keep = [findfirst(==(ρ), gA) for ρ in ρs]
    Outer(sA, sB, σ, sec, junc, gA, keep, collect(ρs))
end
# Y(ρ0, E) for every energy of the batch and every shell (in the near basis): out[q][j].
# Threads over the energies; use one BLAS thread.
function outerY_batch(o::Outer, Es; start = :k)
    Y0 = Vector{Matrix{Float64}}(undef, length(Es))
    Threads.@threads for q in eachindex(Es)
        Y0[q] = near_start(o.junc, far_y(o.sec, Es[q]; start), Es[q])
    end
    kept = near_batch(o.sA, o.gA, Y0, Es; keep = o.keep)
    [[kept[q][i] for i in o.keep] for q in eachindex(Es)]
end
outerY(o::Outer, E; start = :k) = outerY_batch(o, [E]; start)[1]
