# Outer function of the matched solution, pointwise, with its local energy.
#
#   Ψ = ρ^{-5/2} (sin φ cos φ)^{-1} Σ_{l,k} F_lk(ρ) g_k(φ) P̃_l(x),   r1 = ρ cos φ ≥ r2 = ρ sin φ.
# Near zone ρ0 ≤ ρ ≤ ρa: basis and sectors of ../outer_cc/hscc.jl. Far zone ρ ≥ ρa: mapped
# basis and sectors of ../excited/far.jl. The decaying solutions are summarised by
# Y(ρ) = F'F⁻¹, propagated inward exactly as in the matching (far zone from ρmax, junction,
# near zone); here the transfer matrices of every sector are kept as well, and the channel
# vector fixed by the match, F(ρ0) = projection of Ψ_in on the channel basis (`F0`; see
# le.jl for the quadrature), is carried outward with them (stable: on the
# decaying subspace the transfer matrices are contractions). In the far zone the function
# continues with the projection F_B(ρa) = Cᵀ F_A(ρa) (C: cross Gram matrix of the two bases).
#
# Local energy: (HΨ - EΨ)/Ψ with the exact potential, analytic derivatives of the surface
# functions in φ and x, and F'' = W(ρ) F from the coupled equations. That is the residual of
# the angular truncation. The propagated F satisfies F'' = WF up to the radial step error,
# which is checked separately (five-point differences of F' = Y F on inserted grid points,
# two spacings; `outer_check.jl`).
include(joinpath(@__DIR__, "..", "excited", "match_exc.jl"))

# g_k, g_k', g_k'' of the mapped basis (far.jl gives the first two).
function mbasis2(N, σ, φ)
    c = mapc(σ)
    t = log1p(φ / c) / σ
    tp = 1 / (σ * (φ + c))
    P = HSCC.jacobi(N, 0, 2, 2t - 1)
    Q1 = HSCC.jacobi(N, 1, 3, 2t - 1)
    Q2 = HSCC.jacobi(N, 2, 4, 2t - 1)
    g = zeros(N)
    g1 = zeros(N)
    g2 = zeros(N)
    for k = 0:(N-1)
        nrm = sqrt(2k + 3)
        dP = k > 0 ? (k + 3) / 2 * Q1[k] : 0.0
        d2P = k > 1 ? (k + 3) * (k + 4) / 4 * Q2[k-1] : 0.0
        h = nrm * t * P[k+1]
        hp = nrm * (P[k+1] + 2t * dP)
        hpp = nrm * (4dP + 4t * d2P)
        g[k+1] = sqrt(tp) * h
        g1[k+1] = tp^1.5 * (hp - σ * h / 2)
        g2[k+1] = tp^2.5 * (hpp - 2σ * hp + 0.75 * σ^2 * h)
    end
    g, g1, g2
end

# Ψ ρ^{5/2} and (H - E)Ψ/Ψ from the basis values (g, g'') at φ, for F and F'' = F2.
function point_residual(L, N, g, g2, E, ρ, φ, x, F, F2; omx = 1 - x)
    P = HSCC.plegendre(L, x)
    sn, cn = sin(φ), cos(φ)
    # 1 - 2 sin φ cos φ x = (cos φ - sin φ)² + 2 sin φ cos φ (1 - x)
    pot = (-HSCC.Zn / cn - HSCC.Zn / sn + 1 / sqrt((cn - sn)^2 + 2sn * cn * omx)) / ρ
    num = 0.0
    den = 0.0
    for l = 0:L, k = 1:N
        i = l * N + k
        ang = -g2[k] + (l * (l + 1) * (1 / sn^2 + 1 / cn^2) - 0.25) * g[k]
        num += P[l+1] * (-F2[i] * g[k] / 2 + F[i] * ang / (2ρ^2) + (pot - E) * F[i] * g[k])
        den += P[l+1] * F[i] * g[k]
    end
    (; Ψ = ρ^-2.5 * den / (sn * cn), eloc = num / den)
end

struct OuterFn
    E::Float64
    LA::Int
    NA::Int
    gA::Vector{Float64}
    FA::Vector{Vector{Float64}}       # F at every near grid point
    WFA::Vector{Vector{Float64}}      # W F
    dFA::Dict{Int,Vector{Float64}}    # F' = Y F where Y was kept
    LB::Int
    NB::Int
    σ::Float64
    gB::Vector{Float64}               # far grid points up to ρP
    FB::Vector{Vector{Float64}}
    WFB::Vector{Vector{Float64}}
    dFB::Vector{Vector{Float64}}
    Y0err::Float64                    # ‖Y(ρ0) - Y of the matching run‖ / ‖Y‖
    lostA::Float64                    # ‖(1 - CCᵀ)F_A(ρa)‖ / ‖F_A(ρa)‖
end

# far_y of far.jl, keeping the sector transfer matrices and y at the inner end of the half
# sectors q ≤ nq.
function far_y_transfer(sec::Sectors, E, nq)
    S = length(sec.u)
    k = [sqrt(max(2(v - E), 1e-12)) for v in sec.u[S]]
    y = Matrix(Diagonal(-k))
    c = similar(k)
    sv = similar(k)
    Xs = Vector{Matrix{Float64}}(undef, nq)
    ys = Vector{Matrix{Float64}}(undef, nq)
    for q = S:-1:1
        uq = sec.u[q]
        for i in eachindex(uq)
            c[i], sv[i] = HSCC.cs(2(uq[i] - E), sec.h[q])
        end
        q <= nq && (yout = copy(y))
        X = (Diagonal(c) - y) \ Matrix(Diagonal(sv))
        y = Diagonal(sv) * X - Diagonal(c)
        y = (y + y') / 2
        q <= nq && (Xs[q] = X; ys[q] = yout)       # ys[q]: y at the outer end, basis T_q
        q > 1 && (y = sec.O[q-1] * y * sec.O[q-1]'; y = (y + y') / 2)
    end
    y, Xs, ys
end

# `m`: one entry of data/match_L*.jls. `extra`: radii inserted in the near grid. `keepY`:
# near radii at which F' is wanted (must be grid points: ρ0, ρa or in `extra`).
function OuterFn(
    m;
    extra = Float64[],
    keepY = Float64[],
    ρP = 30.0,
    verbose = false,
    F0 = m.F,
)
    c = m.config
    E = m.E
    oc = NamedTuple{keys(BASE)}(c)
    o = Outer([m.ρ0]; oc...)
    sA, sB, sec = o.sA, o.sB, o.sec
    # far zone
    gBall = sec.g
    nP = findlast(<=(ρP), gBall)
    y, Xs, ys = far_y_transfer(sec, E, 2(nP - 1))
    Y = near_start(o.junc, y, E)
    # near zone, inward
    gA = HSCC.grid(sort(unique(vcat(m.ρ0, extra, c.ρa))), c.η)
    M = length(gA)
    keep = [findfirst(==(ρ), gA) for ρ in vcat(m.ρ0, keepY, c.ρa)]
    Ykeep = Dict{Int,Matrix{Float64}}(M => copy(Y))
    Ps = Vector{Matrix{Float64}}(undef, M - 1)
    for i = (M-1):-1:1
        inner, outer = halves2(sA, gA[i], gA[i+1])
        h2 = (gA[i+1] - gA[i]) / 2
        Y1, P1 = HSCC.sector_in(Y, outer.vectors, outer.values, E, h2; transfer = true)
        Y, P2 = HSCC.sector_in(Y1, inner.vectors, inner.values, E, h2; transfer = true)
        Ps[i] = P1 * P2                 # F(g[i+1]) = P_outer P_inner F(g[i])
        i in keep && (Ykeep[i] = copy(Y))
        verbose && i % 20 == 0 && (println("  near sweep at ρ = ", gA[i]); flush(stdout))
    end
    Y0err = norm(Y - m.Y) / norm(m.Y)
    # outward
    FA = Vector{Vector{Float64}}(undef, M)
    FA[1] = copy(F0)
    for i = 1:(M-1)
        FA[i+1] = Ps[i] * FA[i]
    end
    Wn(s, ρ) = 2 .* (Matrix(HSCC.potential(s, 1 / ρ^2, 1 / ρ)) - E * I)
    WFA = [Wn(sA, gA[i]) * FA[i] for i = 1:M]
    dFA = Dict(i => Yk * FA[i] for (i, Yk) in Ykeep)
    # far zone, outward: f in the basis T_q of the current half sector
    C = cross_gram(sA, sB, o.σ)
    f = o.junc.CT' * FA[M]
    lostA = norm(FA[M] - C * (C' * FA[M])) / norm(FA[M])
    T = copy(sec.T1)
    FB = [T * f]
    dFB = [T * (y * f)]
    for q = 1:(2(nP-1))
        f = Xs[q] * f                     # outer end of half sector q, basis T_q
        if iseven(q)
            push!(FB, T * f)
            push!(dFB, T * (ys[q] * f))
        end
        f = sec.O[q]' * f
        T = T * sec.O[q]
    end
    gB = gBall[1:nP]
    WFB = [Wn(sB, gB[i]) * FB[i] for i = 1:nP]
    OuterFn(
        E,
        sA.L,
        sA.N,
        gA,
        FA,
        WFA,
        dFA,
        sB.L,
        sB.N,
        o.σ,
        gB,
        FB,
        WFB,
        dFB,
        Y0err,
        lostA,
    )
end

# Ψ and local energy at near grid index i / far grid index i, at (φ, x = cos θ).
function near_point(of::OuterFn, i, φ, x; F2 = of.WFA[i], omx = 1 - x)
    g, _, g2 = HSCC.gbasis(of.NA, φ)
    point_residual(of.LA, of.NA, g, g2, of.E, of.gA[i], φ, x, of.FA[i], F2; omx)
end
function far_point(of::OuterFn, i, φ, x; omx = 1 - x)
    g, _, g2 = mbasis2(of.NB, of.σ, φ)
    point_residual(of.LB, of.NB, g, g2, of.E, of.gB[i], φ, x, of.FB[i], of.WFB[i]; omx)
end
surfrow(L, N, g, φ, x) =
    (P = HSCC.plegendre(L, x); [g[k] * P[l+1] for l = 0:L for k = 1:N] ./ (sin(φ) * cos(φ)))
# (Ψ, ∂ρΨ) at a near grid point where F' was kept, and at a far grid point
function near_ψdψ(of::OuterFn, i, φ, x)
    ρ = of.gA[i]
    row = surfrow(of.LA, of.NA, HSCC.gbasis(of.NA, φ)[1], φ, x)
    ψ = ρ^-2.5 * dot(row, of.FA[i])
    ψ, ρ^-2.5 * dot(row, of.dFA[i]) - 2.5 / ρ * ψ
end
function far_ψdψ(of::OuterFn, i, φ, x)
    ρ = of.gB[i]
    row = surfrow(of.LB, of.NB, mbasis2(of.NB, of.σ, φ)[1], φ, x)
    ψ = ρ^-2.5 * dot(row, of.FB[i])
    ψ, ρ^-2.5 * dot(row, of.dFB[i]) - 2.5 / ρ * ψ
end
