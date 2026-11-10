# Areal-density (two-dimensional) form of the non-matching pieces.
# In the frame (nhat, a) of a panel write q' = nu nhat + mu a.  From
#   V_c Ahat/sqrt(P) = (2 sqrt(cc)/pi^2) int_0^1 du int_0^inf dsig sig^(-1/2) / [sig l_a' + (1-u^2)(1+t^2)^2 l_m + 2 u^2 t^2 l_a]
# the bracket is D0 (1 - q'.x) with q' in the triangle (a', m = kappa(t) nhat, a); the map (u, sig) -> q' at fixed t is
# rational, and in barycentric coordinates (b1, b2, b3) of q' in that triangle (T = t^2)
#   du dsig sig^(-1/2)/D0 = W d^2q',    W(t; q') = t / [ 2 sqrt2 Area_t sqrt(b1 b3) ((1+T)^2 b3 + 2 T b2) ].
# Hence   L4+[V_c F_p^(j)](x) = (2 sqrt(cc)/pi^2) int d^2q' sum_{k=0,2} rho_k(q') Z[c_k^(j); q'](x),
#         rho_k(q') = int dt L(t) t^k W(t; q')        (fibre integral over the t with q' inside the triangle),
# an x-independent density on a triangle of the Coulomb disk times the elementary zonal solutions.
#   a' = +nhat (V), -nhat (O):  b3 = mu is constant on the fibre, b1 Area_t is rational in T with one simple zero:
#        one square root of a quadratic in t  -> genus 0, rho_k is a combination of dilogarithms (closed_density.jl)
#   a' = -a (A):  b1 and b3 both vary: sqrt((A- - B- T)(A+ - B+ T)), A-+ = 1 -+ mu - nu, B-+ = 1 -+ mu + nu  -> genus 1
include("rep2d.jl")
case_of(c, p) = (((a, nh), (ap, _)) = (geom(p), centre(c)); ap == nh ? :V : ap == (-nh[1], -nh[2]) ? :O : ap == (-a[1], -a[2]) ? :A : :M)
Wbary(t, area, b1, b2, b3) = t / (2sqrt(2.0) * area * sqrt(b1 * b3) * ((1 + t^2)^2 * b3 + 2t^2 * b2))
const DEF = de01(; h = 1 / 8, tmax = 4.0)   # inverse-square-root endpoints: the tail must reach 1e-37
# (rho_0, rho_2) in the native coordinates of each sub-domain (tanh-sinh on the fibre; nothing is formed by cancellation)
#  :Vfan  q' = nhat + s2 (-1, s1):   nu = 1 - s2, mu = s1 s2          (case V, whole triangle (nhat, 0, a))
#  :Ofan  q' = -nhat + s2 (1, s1):   nu = s2 - 1, mu = s1 s2          (case O, triangle (-nhat, 0, a))
#  :Otop, :Atop+-:  mu = +-s2, nu = (1 - s2) s1                       (triangles (0, nhat, +-a))
function rho_num(dom, s1, s1c, s2, s2c)
    r0 = r2 = 0.0
    if dom === :Vfan
        μ = s1 * s2; omμ = s1c + s1 * s2c; den = s2c * (1 + s1) + s1c; T0 = s2 * s1c / den; t0 = sqrt(T0); omt0 = 2s2c / den / (1 + t0)   # 1 - t0
        for (s, sc, ws) in zip(DEF...)
            t = t0 + omt0 * s; T = t^2; dT = omt0 * s * (t + t0)
            b1 = omμ * dT / ((1 + T0) * T); b2 = omμ * T0 * (1 + T) / ((1 + T0) * T)     # b1 + b2 = 1 - mu
            f = ws * omt0 * log((1 + t) / (omt0 * sc)) * Wbary(t, T / (1 + T), b1, b2, μ)
            r0 += f; r2 += f * T
        end
    elseif dom === :Ofan
        μ = s1 * s2; omμ = s1c + s1 * s2c
        for (t, tc, ws) in zip(DEF...)
            T = t^2; κ = tc * (1 + t) / (1 + T)
            b1 = (κ * omμ + s2c) / (1 + κ); b2 = s2 * s1c / (1 + κ)
            f = ws * log((1 + t) / tc) * Wbary(t, 1 / (1 + T), b1, b2, μ)
            r0 += f; r2 += f * T
        end
    else
        T1 = s1c / (1 + s1); t1 = sqrt(T1); omt1 = 2s1 / (1 + s1) / (1 + t1)      # 1 - t1
        for (s, sc, ws) in zip(DEF...)
            t = t1 * s; T = t^2; dT = T1 * sc * (1 + s); omT = (omt1 + t1 * sc) * (1 + t); κ = omT / (1 + T)
            if dom === :Otop
                b1 = s2c * dT / (1 + T1); b2 = s2c * (1 + s1) / (1 + κ); b3 = s2; area = 1 / (1 + T)
            else
                bs = s2c * dT / ((1 + T1) * omT); b2 = s2c * s1 / κ; area = κ
                b1, b3 = dom === :Atopp ? (bs, bs + s2) : (bs + s2, bs)
            end
            f = ws * t1 * log((1 + t) / (omt1 + t1 * sc)) * Wbary(t, area, b1, b2, b3)
            r0 += f; r2 += f * T
        end
    end
    r0, r2
end
# (nu, mu, 1 - |q'|^2, jacobian) of each sub-domain
function dommap(dom, s1, s1c, s2, s2c)
    omf = s2 * (2s2c + s1c * (1 + s1) * s2)
    dom === :Vfan && return (s2c, s1 * s2, omf, s2)
    dom === :Ofan && return (-s2c, s1 * s2, omf, s2)
    (s2c * s1, dom === :Atopm ? -s2 : s2, s2c * (s1c * (1 + s1) + s2 * (1 + s1^2)), s2c)
end
domains(case) = case === :V ? (:Vfan,) : case === :O ? (:Ofan, :Otop) : (:Atopp, :Atopm)
function piece_density(c, p, x; h = 1 / 8, tmax = 4.0, rho = rho_num)
    (a, nh), (ap, cc) = geom(p), centre(c)
    X, Xc, Xw = de01(; h, tmax)
    acc = [zeros(2) for _ in 1:Threads.maxthreadid()]
    for dom in domains(case_of(c, p))
        Threads.@threads for i1 in eachindex(X)
            s = zeros(2)
            for i2 in eachindex(X)
                ν, μ, om, jac = dommap(dom, X[i1], Xc[i1], X[i2], Xc[i2])
                r0, r2 = rho(dom, X[i1], Xc[i1], X[i2], Xc[i2])
                z = zonal6(ν * nh[1] + μ * a[1], ν * nh[2] + μ * a[2], om, x)
                w = Xw[i1] * Xw[i2] * jac
                for j = 1:2
                    s[j] += w * (r0 * dot6(QC[(p, j, 1)], z) + r2 * dot6(QC[(p, j, 2)], z))
                end
            end
            acc[Threads.threadid()] .+= s
        end
    end
    2sqrt(cc) / π^2 .* sum(acc)
end
if abspath(PROGRAM_FILE) == @__FILE__
    include("ref_spectral.jl")
    R = Ref(32)
    for pt in ((0.7, 1.1), (2.2, 0.6)), (c, p) in ((1, :ap), (2, :ap), (0, :r1), (2, :r1), (1, :am), (0, :r2), (1, :r2))
        ref = [interp(R.g, piece(R, c, p, j), pt...) for j = 1:2]
        for h in (1 / 4, 1 / 6, 1 / 8)
            t = @elapsed v = piece_density(c, p, xvec(pt...); h)
            @printf("(%.1f,%.1f) c=%d %s [%s] h=1/%d: j=1 % .13f (%.1e)  j=2 % .13f (%.1e)   %.2f s\n", pt..., c, p, case_of(c, p), round(Int, 1 / h), v[1], v[1] - ref[1], v[2], v[2] - ref[2], t)
        end
    end
end
