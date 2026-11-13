# Hyperspherical close coupling for the outer region ρ ≥ ρ0 of helium S states, on the half
# domain r1 ≥ r2.
#
#   r1 = ρ cos φ, r2 = ρ sin φ, 0 ≤ φ ≤ π/4,  x = cos θ12,
#   Ψ = ρ^{-5/2} (sin φ cos φ)^{-1} Σ_{l,k} F_lk(ρ) g_k(φ) P̃_l(x).
#
# P̃_l are orthonormal Legendre polynomials; g_k(φ) = φ P_k^{(0,2)}(4φ/(π/4)·½ - 1) are
# orthonormal on [0, π/4] and vanish at φ = 0. Exchange symmetry Ψ(r1, r2) = Ψ(r2, r1) is
# ∂_φ Ψ = 0 at φ = π/4, which for u = sin φ cos φ Ψ is ∂_φ u = 0: the natural boundary
# condition of the weak form, so it needs no constraint on the basis. On the half domain
# r2 ≤ r1 always, so 1/r12 = (1/r1) Σ_λ tan^λ φ P_λ(x) has no switch inside the domain.
#
# The coupled equations are F'' = W(ρ) F, W = 2(U(ρ) - E), U = A/(2ρ²) + B/ρ, with
#   A = ∫ g_k' g_k'' + l(l+1) ∫ g g (1/sin² + 1/cos²) - 1/4,      (block diagonal in l)
#   B = ∫ g g (-Z/cos - Z/sin) δ_ll' + Σ_λ ⟨l|P_λ|l'⟩ ∫ g g tan^λ/cos.
# Below the He⁺(1s) threshold every channel is closed for large ρ. The solutions that decay
# for ρ → ∞ are characterised by their log-derivative matrix Y(ρ) = F' F^{-1}, propagated
# inward from ρmax, where Y = -√W. An error δY at ρmax is damped like e^{-2κ(ρmax - ρ)}.
#
# Propagation: fourth-order commutator-free Magnus step. On [a, b], h = b - a, with Gauss
# points c∓ = a + (½ ∓ √3/6)h, the step is two constant-potential half steps of length h/2
# with W = p W(c-) + q W(c+) (inner half) and q W(c-) + p W(c+) (outer half),
# p = ½ + √3/3, q = ½ - √3/3. A constant symmetric W = T w Tᵀ is propagated exactly:
#   Y(a) = T[-c + s (c - TᵀY(b)T)^{-1} s]Tᵀ,   F(b) = T (c - TᵀY(b)T)^{-1} s Tᵀ F(a),
#   c = k coth(k h), s = k / sinh(k h), k = √w  (cot, 1/sin for w < 0).
module HSCC
using LinearAlgebra

const Zn = 2.0
const φm = π / 4

# Gauss-Legendre nodes and weights on [-1, 1].
function gl(n)
    x = zeros(n)
    w = zeros(n)
    for i = 1:n
        t = cos(π * (i - 0.25) / (n + 0.5))
        for _ = 1:100
            p0, p1 = 1.0, t
            for a = 1:(n-1)
                p0, p1 = p1, ((2a + 1) * t * p1 - a * p0) / (a + 1)
            end
            d = n * (t * p1 - p0) / (t^2 - 1)
            dt = p1 / d
            t -= dt
            abs(dt) < 1e-16 && break
        end
        p0, p1 = 1.0, t
        for a = 1:(n-1)
            p0, p1 = p1, ((2a + 1) * t * p1 - a * p0) / (a + 1)
        end
        d = n * (t * p1 - p0) / (t^2 - 1)
        x[n+1-i] = t
        w[n+1-i] = 2 / ((1 - t^2) * d^2)
    end
    x, w
end

# Jacobi polynomials P_0..P_{n-1}^{(a,b)}(x).
function jacobi(n, a, b, x)
    P = zeros(typeof(x), max(n, 1))
    P[1] = 1
    n > 1 && (P[2] = (a - b) / 2 + (a + b + 2) / 2 * x)
    for m = 2:(n-1)
        c = 2m + a + b
        P[m+1] =
            (
                (c - 1) * (c * (c - 2) * x + a^2 - b^2) * P[m] -
                2 * (m + a - 1) * (m + b - 1) * c * P[m-1]
            ) / (2m * (m + a + b) * (c - 2))
    end
    P[1:n]
end

# g_k, g_k', g_k'' at φ, k = 0..N-1.
function gbasis(N, φ)
    x = 2φ / φm - 1
    dx = 2 / φm
    P = jacobi(N, 0, 2, x)
    P1 = zeros(N)
    P2 = zeros(N)
    Q1 = jacobi(N, 1, 3, x)
    Q2 = jacobi(N, 2, 4, x)
    for k = 1:(N-1)
        P1[k+1] = (k + 3) / 2 * Q1[k]
    end
    for k = 2:(N-1)
        P2[k+1] = (k + 3) * (k + 4) / 4 * Q2[k-1]
    end
    nrm = [sqrt((2k + 3) / φm^3) for k = 0:(N-1)]
    g = nrm .* φ .* P
    g1 = nrm .* (P .+ φ * dx .* P1)
    g2 = nrm .* (2dx .* P1 .+ φ * dx^2 .* P2)
    g, g1, g2
end

# Orthonormal Legendre P̃_0..P̃_L at x.
function plegendre(L, x)
    P = zeros(typeof(x), L + 1)
    P[1] = 1
    L >= 1 && (P[2] = x)
    for l = 2:L
        P[l+1] = ((2l - 1) * x * P[l] - (l - 1) * P[l-1]) / l
    end
    [sqrt((2l + 1) / 2) * P[l+1] for l = 0:L]
end
function legendre_plain(L, x)
    P = zeros(typeof(x), L + 1)
    P[1] = 1
    L >= 1 && (P[2] = x)
    for l = 2:L
        P[l+1] = ((2l - 1) * x * P[l] - (l - 1) * P[l-1]) / l
    end
    P
end

struct System
    L::Int
    N::Int
    A::Matrix{Float64}
    B::Matrix{Float64}
end
Base.size(s::System) = (s.L + 1) * s.N

function System(L, N; Nq = 3N + 40)
    xq, wq = gl(Nq)
    φ = φm .* (xq .+ 1) ./ 2
    w = wq .* (φm / 2)
    G = zeros(Nq, N)
    G1 = zeros(Nq, N)
    for i = 1:Nq
        g, g1, _ = gbasis(N, φ[i])
        G[i, :] = g
        G1[i, :] = g1
    end
    integ(f) = G' * (w .* f.(φ) .* G)
    Kin = G1' * (w .* G1)
    cen = integ(t -> 1 / sin(t)^2 + 1 / cos(t)^2)
    nuc = integ(t -> -Zn / cos(t) - Zn / sin(t))
    Iλ = [integ(t -> tan(t)^λ / cos(t)) for λ = 0:(2L)]
    # ⟨l|P_λ|l'⟩ with orthonormal Legendre functions
    xg, wg = gl(2L + 2 + L)
    Pn = reduce(hcat, [plegendre(L, t) for t in xg])          # (L+1) × nodes
    Pp = reduce(hcat, [legendre_plain(2L, t) for t in xg])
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
    System(L, N, (A + A') / 2, (B + B') / 2)
end

potential(s::System, i2, i1) = Symmetric(s.A .* (i2 / 2) .+ s.B .* i1)
adiabatic(s::System, ρ) = eigen(potential(s, 1 / ρ^2, 1 / ρ))

function cs(w, h)
    abs(w) * h^2 < 1e-10 && return (1 / h + w * h / 3, 1 / h - w * h / 6)
    if w > 0
        k = sqrt(w)
        e = exp(-2k * h)
        (k * (1 + e) / (1 - e), 2k * exp(-k * h) / (1 - e))
    else
        q = sqrt(-w)
        (q * cot(q * h), q / sin(q * h))
    end
end

# One constant-potential sector of length h, inward. Returns Y at the inner end and, if
# wanted, the transfer matrix P with F(outer end) = P F(inner end).
function sector_in(Y, T, u, E, h; transfer = false)
    Yt = T' * Y * T
    c = similar(u)
    s = similar(u)
    for i in eachindex(u)
        c[i], s[i] = cs(2(u[i] - E), h)
    end
    M = Diagonal(c) - Yt
    X = M \ Matrix(Diagonal(s))
    Ya = T * (Diagonal(s) * X - Diagonal(c)) * T'
    (Ya + Ya') / 2, transfer ? T * X * T' : nothing
end
# Same sector, outward, for the solutions regular at ρ = 0.
function sector_out(Y, T, u, E, h)
    Yt = T' * Y * T
    c = similar(u)
    s = similar(u)
    for i in eachindex(u)
        c[i], s[i] = cs(2(u[i] - E), h)
    end
    X = (Diagonal(c) + Yt) \ Matrix(Diagonal(s))
    Yb = T * (Diagonal(c) - Diagonal(s) * X) * T'
    (Yb + Yb') / 2
end

const pm = 0.5 + sqrt(3) / 3
const qm = 0.5 - sqrt(3) / 3
function halves(s::System, a, b)
    h = b - a
    c1 = a + (0.5 - sqrt(3) / 6) * h
    c2 = a + (0.5 + sqrt(3) / 6) * h
    inner = eigen(potential(s, pm / c1^2 + qm / c2^2, pm / c1 + qm / c2))
    outer = eigen(potential(s, qm / c1^2 + pm / c2^2, qm / c1 + pm / c2))
    inner, outer
end

# Grid through the given break points with steps h ≈ η ρ^pw.
function grid(breaks, η; pw = 1.0)
    g = [float(breaks[1])]
    for i = 2:length(breaks)
        a, b = breaks[i-1], breaks[i]
        m =
            pw == 1 ? ceil(Int, log(b / a) / η) :
            ceil(Int, (b^(1 - pw) - a^(1 - pw)) / ((1 - pw) * η))
        for j = 1:m
            push!(
                g,
                pw == 1 ? a * (b / a)^(j / m) :
                (a^(1 - pw) + j / m * (b^(1 - pw) - a^(1 - pw)))^(1 / (1 - pw)),
            )
        end
        g[end] = b
    end
    g
end

# Inward sweep of the decaying solutions. Returns Y[(i, iE)] for the grid indices in `keep`
# and, for energy index `iEP`, the transfer matrices of both half steps of every step whose
# outer end is ≤ ρP: P[i] = (P_inner, P_outer), F(g[i+1]) = P_outer P_inner F(g[i]).
function sweep(s::System, Es, g; keep = [1], ρP = 0.0, iEP = 1, verbose = false)
    M = length(g)
    e = adiabatic(s, g[M])
    Y = [
        Matrix(
            e.vectors *
            Diagonal([-sqrt(max(2(u - E), 1e-12)) for u in e.values]) *
            e.vectors',
        ) for E in Es
    ]
    out = Dict{Tuple{Int,Int},Matrix{Float64}}()
    P = Dict{Int,Tuple{Matrix{Float64},Matrix{Float64}}}()
    M in keep && foreach(iE -> out[(M, iE)] = copy(Y[iE]), eachindex(Es))
    for i = (M-1):-1:1
        a, b = g[i], g[i+1]
        h2 = (b - a) / 2
        inner, outer = halves(s, a, b)
        st = b <= ρP
        Po = Pi = nothing
        for iE in eachindex(Es)
            Y1, P1 = sector_in(
                Y[iE],
                outer.vectors,
                outer.values,
                Es[iE],
                h2;
                transfer = st && iE == iEP,
            )
            Y2, P2 = sector_in(
                Y1,
                inner.vectors,
                inner.values,
                Es[iE],
                h2;
                transfer = st && iE == iEP,
            )
            Y[iE] = Y2
            st && iE == iEP && (Po = P1; Pi = P2)
        end
        st && (P[i] = (Pi, Po))
        i in keep && foreach(iE -> out[(i, iE)] = copy(Y[iE]), eachindex(Es))
        verbose && i % 50 == 0 && (println("  sweep at ρ = ", a); flush(stdout))
    end
    out, P
end

# Outward sweep of the regular solutions from ρ = g[1] (small) to g[end]; Y at the end.
function sweep_regular(s::System, E, g)
    r = (0:s.L) .* s.N
    e = eigen(Symmetric(s.A))
    Y = Matrix(
        e.vectors *
        Diagonal([(0.5 + sqrt(max(a + 0.25, 0.0))) / g[1] for a in e.values]) *
        e.vectors',
    )
    for i = 1:(length(g)-1)
        a, b = g[i], g[i+1]
        inner, outer = halves(s, a, b)
        Y = sector_out(Y, inner.vectors, inner.values, E, (b - a) / 2)
        Y = sector_out(Y, outer.vectors, outer.values, E, (b - a) / 2)
    end
    Y
end

# Row vector of the surface functions g_k(φ) P̃_l(x) / (sin φ cos φ) at one point.
function surface_row(s::System, φ, x)
    g, _, _ = gbasis(s.N, φ)
    P = plegendre(s.L, x)
    v = zeros(size(s))
    sc = sin(φ) * cos(φ)
    for l = 0:s.L, k = 1:s.N
        v[l*s.N+k] = g[k] * P[l+1] / sc
    end
    v
end

# (H - E)Ψ / Ψ at (ρ, φ, x) for channel vectors F and F'' = d²F/dρ², with the exact 1/r12.
function local_residual(s::System, E, ρ, φ, x, F, F2)
    g, _, g2 = gbasis(s.N, φ)
    P = plegendre(s.L, x)
    sn, cn = sin(φ), cos(φ)
    pot = (-Zn / cn - Zn / sn + 1 / sqrt(1 - 2sn * cn * x)) / ρ
    num = 0.0
    den = 0.0
    for l = 0:s.L, k = 1:s.N
        i = l * s.N + k
        ang = -g2[k] + (l * (l + 1) * (1 / sn^2 + 1 / cn^2) - 0.25) * g[k]
        num += P[l+1] * (-F2[i] * g[k] / 2 + F[i] * ang / (2ρ^2) + (pot - E) * F[i] * g[k])
        den += P[l+1] * F[i] * g[k]
    end
    num / den
end

end # module
