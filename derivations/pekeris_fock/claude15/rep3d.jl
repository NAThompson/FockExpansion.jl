# Uniform three-dimensional representation of L4+[V_c x F_p^(j)] for every panel p and Coulomb centre c:
#   Ahat/sqrt(P) = (2/pi) asin(sqrt(P)/E)/sqrt(P) = (2/pi) int_0^1 du [ (1-u^2) E^2 + u^2 lam^2 ]^(-1/2),   E^2 = P + lam^2,
#   E^2 = (1+t^2)^2 (1 - m.x), m = kappa(t) nhat, kappa = (1-t^2)/(1+t^2);   lam^2 = 2 t^2 (1 - a.x);
#   V_c = sqrt(cc) (1 - a'.x)^(-1/2);   Feynman: (l_a' N l_q)^(-1/2) = (1/pi) N^(-1/2) int_0^1 dtau/sqrt(tau(1-tau)) / l_q',
#   q = (W2 m + W3 a)/N, W2 = (1-u^2)(1+t^2)^2, W3 = 2 u^2 t^2, N = W2 + W3, q' = tau a' + (1-tau) q.
# So  L4+[V_c F_p^(j)](x) = (2 sqrt(cc)/pi^2) int dt L(t) int du N^(-1/2) int dtau/sqrt(tau(1-tau)) Z[Q_t^(j); q'](x),
# Z[Q; q] = L4+[Q(x)/(1 - q.x)] elementary (zonal6).
include("panels.jl")
include("zonal.jl")
geom(p) = p === :ap ? ((0.0, 1.0), (-1.0, 0.0)) : p === :am ? ((0.0, 1.0), (1.0, 0.0)) : p === :r1 ? ((-1.0, 0.0), (0.0, 1.0)) : ((1.0, 0.0), (0.0, 1.0))  # (a, nhat)
centre(c) = c == 0 ? ((0.0, 1.0), 1.0) : c == 1 ? ((-1.0, 0.0), 2.0) : ((1.0, 0.0), 2.0)       # (a', cc)
const QC = Dict((p, j, k) => quadcoef((x1, x2) -> cpoly(p, j, by2(p, x1, x2)...)[k]) for p in PANELS, j in 1:2, k in 1:2)
xvec(α, θ) = [cos(α), sin(α) * cos(θ), sin(α) * sin(θ), 0.0]
function piece3d(c, p, x; h = 1 / 4, tmax = 3.2)
    (a, nh), (ap, cc) = geom(p), centre(c)
    T, Tc, Tw = de01(; h, tmax)
    ada = ap[1] * a[1] + ap[2] * a[2]; adn = ap[1] * nh[1] + ap[2] * nh[2]
    acc = [zeros(2) for _ in 1:Threads.maxthreadid()]
    Threads.@threads for it in eachindex(T)
        t, tc, wt = T[it], Tc[it], Tw[it]
        L = log((1 + t) / tc)
        κ = tc * (1 + t) / (1 + t^2); omκ = 2t^2 / (1 + t^2)          # 1 - kappa
        s = zeros(2)
        for iu in eachindex(T)
            u, uc, wu = T[iu], Tc[iu], Tw[iu]
            W2 = uc * (1 + u) * (1 + t^2)^2; W3 = 2u^2 * t^2; N = W2 + W3
            q = ((W2 * κ * nh[1] + W3 * a[1]) / N, (W2 * κ * nh[2] + W3 * a[2]) / N)
            omq = (W2^2 * 4t^2 / (1 + t^2)^2 + 2W2 * W3) / N^2          # 1 - |q|^2
            oaq = (W2 * (adn == 1 ? omκ : 1 - κ * adn) + W3 * (1 - ada)) / N   # 1 - a'.q
            for iφ in eachindex(T)
                φ = π / 2 * T[iφ]; τ = sin(φ)^2; τc = cos(φ)^2
                q1, q2 = τ * ap[1] + τc * q[1], τ * ap[2] + τc * q[2]
                om = τc^2 * omq + 2τ * τc * oaq
                z = zonal6(q1, q2, om, x)
                w = wt * wu * Tw[iφ] * π * L / sqrt(N)                 # dtau/sqrt(tau(1-tau)) = 2 dphi = pi dT
                for j = 1:2
                    s[j] += w * (dot6(QC[(p, j, 1)], z) + t^2 * dot6(QC[(p, j, 2)], z))
                end
            end
        end
        acc[Threads.threadid()] .+= s
    end
    2sqrt(cc) / π^2 .* sum(acc)
end
if abspath(PROGRAM_FILE) == @__FILE__
    include("ref_spectral.jl")
    R = Ref(32)
    pt = (0.7, 1.1)
    for (c, p) in ((0, :ap), (1, :ap), (2, :ap), (0, :r1), (1, :r1), (2, :r1))
        ref = [interp(R.g, piece(R, c, p, j), pt...) for j = 1:2]
        for h in (1 / 3, 1 / 4, 1 / 6)
            t = @elapsed v = piece3d(c, p, xvec(pt...); h)
            @printf("c=%d %s h=1/%d: j=1 % .12f (%.1e)  j=2 % .12f (%.1e)   %.1f s\n", c, p, round(Int, 1 / h), v[1], v[1] - ref[1], v[2], v[2] - ref[2], t)
        end
    end
end
