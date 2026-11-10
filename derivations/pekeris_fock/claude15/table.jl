# Verification table: every (centre, panel) function L4+[V_c F_p^(j)], j = 1, 2, from its integral representations
# against the spectral L4+ (Float64, n = 32 and 48 agree to 1e-16).  usage: julia -t 8 --project=../../.. table.jl
include("core_pan.jl")
include("ref_spectral.jl")
R = Ref(40)
pts = ((0.7, 1.1), (1.3, 2.4), (2.2, 0.6), (0.25, 0.4))
core_pan(1.0, 1.0); piece3d(1, :ap, xvec(1.0, 1.0))
names = Dict(0 => "e2 (1/xi)", 1 => "-e1 (1/r1)", 2 => "+e1 (1/r2)")
println("centre      panel case | max abs error over ", length(pts), " points and j = 1, 2:  2-D form (time)   3-D form h=1/6 (time)  h=1/8")
for c in 0:2, p in PANELS
    e2 = e3 = e3b = 0.0; t2 = t3 = 0.0
    for pt in pts
        x = xvec(pt...)
        ref = [interp(R.g, piece(R, c, p, j), pt...) for j = 1:2]
        t2 += @elapsed v2 = (c, p) in MATCH ? piece2d(c, p, x; h = 1 / 12) : piece_density(c, p, x; h = 1 / 12, rho = case_of(c, p) === :A ? rho_num : rho_hybrid)
        t3 += @elapsed v3 = piece3d(c, p, x; h = 1 / 6)
        v3b = piece3d(c, p, x; h = 1 / 8)
        e2 = max(e2, maximum(abs, v2 .- ref)); e3 = max(e3, maximum(abs, v3 .- ref)); e3b = max(e3b, maximum(abs, v3b .- ref))
    end
    @printf("%-11s %s   %s    | %.1e (%.2f s)   %.1e (%.2f s)   %.1e\n", names[c], p, case_of(c, p), e2, t2 / length(pts), e3, t3 / length(pts), e3b)
end
