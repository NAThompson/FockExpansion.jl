# Two-dimensional representation of the matching pieces (Coulomb centre = smoothing centre a of the panel):
#   V_a Ahat/sqrt(P) = sqrt(cc/l_a) (2/pi) lam int_0^1 du/(lam^2 + P u^2),  lam = t sqrt(2 l_a)  =>  the l_a cancels:
#   = (2 sqrt(2 cc) t/pi) int_0^1 du / D,   D = 2 t^2 (1-u^2) l_a + u^2 (1+t^2)^2 l_m = D0 (1 - q.x),
#   q = (2 t^2 (1-u^2) a + u^2 (1-t^4) nhat)/D0,  D0 = 2 t^2 (1-u^2) + u^2 (1+t^2)^2,  1 - |q|^2 = 4 t^2 u^2 (1+t^2)^2/D0^2.
#   L4+[V_a F_p^(j)](x) = (2 sqrt(2 cc)/pi) int_0^1 dt t L(t) int_0^1 du Z[Q_t^(j); q](x)/D0.
# Matching pairs: (c, p) = (0, :ap), (0, :am), (1, :r1), (2, :r2).
include("rep3d.jl")
const MATCH = ((0, :ap), (0, :am), (1, :r1), (2, :r2))
function piece2d(c, p, x; h = 1 / 8, tmax = 3.2)
    (c, p) in MATCH || error("not a matching pair")
    (a, nh), (_, cc) = geom(p), centre(c)
    T, Tc, Tw = de01(; h, tmax)
    s = zeros(2)
    for it in eachindex(T), iu in eachindex(T)
        t, tc, u, uc = T[it], Tc[it], T[iu], Tc[iu]
        Wa = 2t^2 * uc * (1 + u); Wm = u^2 * (1 + t^2)^2; D0 = Wa + Wm
        q1 = (Wa * a[1] + u^2 * tc * (1 + t) * (1 + t^2) * nh[1]) / D0
        q2 = (Wa * a[2] + u^2 * tc * (1 + t) * (1 + t^2) * nh[2]) / D0
        om = 4t^2 * u^2 * (1 + t^2)^2 / D0^2
        z = zonal6(q1, q2, om, x)
        w = Tw[it] * Tw[iu] * t * log((1 + t) / tc) / D0
        for j = 1:2
            s[j] += w * (dot6(QC[(p, j, 1)], z) + t^2 * dot6(QC[(p, j, 2)], z))
        end
    end
    2sqrt(2cc) / π .* s
end
if abspath(PROGRAM_FILE) == @__FILE__
    include("ref_spectral.jl")
    R = Ref(32)
    for pt in ((0.7, 1.1), (1.3, 2.4), (2.2, 0.6)), (c, p) in MATCH
        ref = [interp(R.g, piece(R, c, p, j), pt...) for j = 1:2]
        for h in (1 / 4, 1 / 6, 1 / 8)
            t = @elapsed v = piece2d(c, p, xvec(pt...); h)
            @printf("(%.1f,%.1f) c=%d %s h=1/%d: j=1 % .13f (%.1e)  j=2 % .13f (%.1e)   %.3f s\n", pt..., c, p, round(Int, 1 / h), v[1], v[1] - ref[1], v[2], v[2] - ref[2], t)
        end
    end
end
