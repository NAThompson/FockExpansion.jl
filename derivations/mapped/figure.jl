# mapped.png from data/fig_rho.csv, data/fig_coef.csv, data/best.csv (figdata.jl, best.jl).
# Transparent background, light ink. usage: julia --project=../matching figure.jl
using CairoMakie, Printf
function readcsv(file)
    lines = readlines(file)
    names = Symbol.(split(lines[1], ","))
    cols = [Float64[] for _ in names]
    extra = String[]
    for l in lines[2:end]
        parts = split(l, ",")
        for (j, p) in enumerate(parts)
            v = tryparse(Float64, p)
            v === nothing ? push!(extra, String(p)) : push!(cols[j], v)
        end
    end
    NamedTuple{Tuple(names[1:count(!isempty, cols)])}(Tuple(c for c in cols if !isempty(c)))
end
dd = joinpath(@__DIR__, "data")
R = readcsv(joinpath(dd, "fig_rho.csv"))
C = readcsv(joinpath(dd, "fig_coef.csv"))
B = readcsv(joinpath(dd, "best.csv"))
ink = RGBf(0.86, 0.86, 0.86)
col = (
    plain = RGBf(0.95, 0.45, 0.40),
    dres = RGBf(0.98, 0.72, 0.35),
    A = RGBf(0.85, 0.55, 0.95),
    floor = RGBf(0.60, 0.60, 0.60),
    B = RGBf(0.40, 0.85, 0.95),
    B2 = RGBf(0.55, 0.95, 0.60),
    Bm = RGBf(0.35, 0.60, 1.00),
)
set_theme!(
    Theme(
        fontsize = 17,
        textcolor = ink,
        Axis = (;
            backgroundcolor = :transparent,
            xgridcolor = (ink, 0.15),
            ygridcolor = (ink, 0.15),
            bottomspinecolor = ink,
            leftspinecolor = ink,
            topspinecolor = ink,
            rightspinecolor = ink,
            xtickcolor = ink,
            ytickcolor = ink,
            xticklabelcolor = ink,
            yticklabelcolor = ink,
            xlabelcolor = ink,
            ylabelcolor = ink,
            titlecolor = ink,
        ),
        Legend = (;
            backgroundcolor = (:black, 0.35),
            framevisible = false,
            labelcolor = ink,
            labelsize = 14,
            rowgap = -4,
            patchsize = (26, 14),
        ),
    ),
)
clip(v; lo = 1e-18, hi = 1e18) = [isfinite(x) ? clamp(x, lo, hi) : NaN for x in v]
logt(a, b; step = 2) = (
    v = [10.0^e for e = a:step:b];
    (
        v,
        [
            e == 0 ? "1" :
            "10" * replace(
                string(e),
                r"[-0-9]" =>
                    c -> Dict(
                        '-' => "⁻",
                        '0' => "⁰",
                        '1' => "¹",
                        '2' => "²",
                        '3' => "³",
                        '4' => "⁴",
                        '5' => "⁵",
                        '6' => "⁶",
                        '7' => "⁷",
                        '8' => "⁸",
                        '9' => "⁹",
                    )[c[1]],
            ) for e = a:step:b
        ],
    )
)
f = Figure(size = (2200, 620), backgroundcolor = :transparent)

# (a) cancellation
ax = Axis(
    f[1, 1];
    yscale = log10,
    xlabel = "ρ",
    ylabel = "largest term / sum",
    title = "(a) cancellation, ray r₂/r₁ = tan 0.3, θ₁₂ = 1.1",
    yticks = logt(0, 16; step = 4),
    xticks = 0:4:28,
)
m = R.rho .<= 8
lines!(
    ax,
    R.rho[m],
    clip(R.plainC[m]);
    color = col.plain,
    linewidth = 2.5,
    label = "plain Fock, ρᵏ lnᵖρ",
)
lines!(
    ax,
    R.rho[m],
    clip(R.dresC[m]);
    color = col.dres,
    linewidth = 2.5,
    label = "dressed, κ = 2.41 (ρᵏ kept)",
)
lines!(
    ax,
    R.rho[m],
    clip(R.AC[m]);
    color = col.A,
    linewidth = 2.5,
    label = "map A: x = ρ/(ρ+1), logs kept, n ≤ 80",
)
lines!(
    ax,
    R.rho[R.rho .<= 5],
    clip(R.floorC[R.rho .<= 5]);
    color = col.floor,
    linewidth = 2,
    linestyle = :dash,
    label = "log sectors |lnᵖρ F_p| / |Ψ|",
)
lines!(
    ax,
    R.rho,
    clip(R.BC);
    color = col.B,
    linewidth = 3,
    label = "map B: x = (ρ−c)/(ρ+c), c = ½",
)
ylims!(ax, 0.2, 1e17)
xlims!(ax, 0, 28.5)
axislegend(ax; position = :rt)

# (b) error of the partial sums
ax = Axis(
    f[1, 2];
    yscale = log10,
    xlabel = "ρ",
    ylabel = "|Ψ_N / Ψ_ref − 1|",
    title = "(b) partial sums against ρ (same ray)",
    yticks = logt(-16, 2; step = 2),
    xticks = 0:4:28,
)
lines!(
    ax,
    R.rho,
    clip(R.plainE; hi = 1e3);
    color = col.plain,
    linewidth = 2.5,
    label = "plain, K = 80",
)
lines!(
    ax,
    R.rho,
    clip(R.AE3; hi = 1e3);
    color = col.A,
    linewidth = 2.5,
    label = "map A, c = 3, N = 80",
)
lines!(
    ax,
    R.rho,
    clip(R.AE1; hi = 1e3);
    color = col.A,
    linewidth = 2.5,
    linestyle = :dot,
    label = "map A, c = 1, κ = 2.41, N = 80",
)
lines!(
    ax,
    R.rho,
    clip(R.Bm05; hi = 1e3);
    color = col.Bm,
    linewidth = 2.5,
    label = "map B, matched constants, c = ½, N = 50",
)
lines!(
    ax,
    R.rho,
    clip(R.Bf05; hi = 1e3);
    color = col.B,
    linewidth = 3,
    label = "map B, decay-fitted constants, c = ½, N = 80",
)
lines!(
    ax,
    R.rho,
    clip(R.Bf1; hi = 1e3);
    color = col.B2,
    linewidth = 2.5,
    label = "map B, decay-fitted, c = 1, N = 40",
)
lines!(
    ax,
    R.rho,
    clip(R.self; hi = 1e3);
    color = ink,
    linewidth = 2,
    linestyle = :dot,
    label = "map B internal: (c = ½, N = 80) vs (c = 1, N = 40)",
)
m8 = R.rho .<= 8
lines!(
    ax,
    R.rho[m8],
    clip(R.refunc[m8]; hi = 1e3);
    color = col.floor,
    linewidth = 2,
    linestyle = :dash,
    label = "references: close coupling vs Hylleraas (ρ ≤ 8)",
)
ylims!(ax, 1e-17, 1e3)
xlims!(ax, 0, 28.5)
text!(
    ax,
    9,
    3e-1;
    text = "Ψ_ref: Fock sum for ρ ≤ 3, close-coupling\nouter function beyond (limits the map-B curves)",
    color = ink,
    fontsize = 13,
    align = (:left, :bottom),
)
axislegend(ax; position = :rb)

# (c) coefficients
ax = Axis(
    f[1, 3];
    yscale = log10,
    xlabel = "n",
    ylabel = "|coefficient of xⁿ|",
    title = "(c) mapped coefficients (same ray)",
    yticks = logt(-4, 16; step = 4),
)
lines!(
    ax,
    C.n,
    clip(C.resp; lo = 1e-6);
    color = col.plain,
    linewidth = 2.5,
    label = "map B, c = 1: an unphysical regular solution (∂Ψ/∂a₂₁)",
)
lines!(
    ax,
    C.n,
    clip(C.Amax; lo = 1e-6);
    color = col.A,
    linewidth = 2.5,
    label = "map A, c = 1, κ = 2.41: max_p |d_pn|",
)
lines!(
    ax,
    C.n,
    clip(C.bm1; lo = 1e-6);
    color = col.Bm,
    linewidth = 2.5,
    label = "map B, c = 1, matched constants (1e-10)",
)
lines!(
    ax,
    C.n,
    clip(C.bf1; lo = 1e-6);
    color = col.B2,
    linewidth = 2.5,
    label = "map B, c = 1, decay-fitted (k ≤ 40)",
)
lines!(
    ax,
    C.n,
    clip(C.bf05; lo = 1e-6);
    color = col.B,
    linewidth = 3,
    label = "map B, c = ½, decay-fitted",
)
lines!(
    ax,
    C.n[4:end],
    [0.03 * n^-0.75 for n in C.n[4:end]];
    color = col.floor,
    linestyle = :dash,
    linewidth = 2,
    label = "n^(−3/4)",
)
ylims!(ax, 1e-5, 1e17)
axislegend(ax; position = :lt)

# (d) energy from the decay condition
ax = Axis(
    f[1, 4];
    yscale = log10,
    xlabel = "free constants (all a_kl with k ≤ 16 … 40)",
    ylabel = "|E − E_ref|",
    title = "(d) E from decay of the coefficients alone",
    yticks = logt(-14, -4),
    xticks = [24, 35, 48, 63, 80, 99, 120],
)
scatterlines!(
    ax,
    B.constants,
    B.RS;
    color = col.floor,
    linewidth = 2,
    linestyle = :dash,
    markersize = 9,
    label = "internal bound R/S",
)
scatterlines!(
    ax,
    B.constants,
    B.dE;
    color = col.B,
    linewidth = 3,
    markersize = 13,
    label = "decay condition, map B",
)
hlines!(
    ax,
    [8.8e-10];
    color = col.dres,
    linewidth = 2,
    label = "shell + close coupling, l ≤ 40, 80 constants",
)
hlines!(
    ax,
    [1e-11];
    color = col.dres,
    linewidth = 2,
    linestyle = :dot,
    label = "same, extrapolated in l",
)
ylims!(ax, 3e-15, 1e-3)
axislegend(ax; position = :lb)
colgap!(f.layout, 18)
save(joinpath(@__DIR__, "mapped.png"), f; px_per_unit = 1)
println("wrote mapped.png")
