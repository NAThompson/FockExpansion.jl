# Figure: cancellation factor vs ρ, and extrapolation error vs ρ, plain vs dressed.
# usage: julia --project=../../examples plot.jl outdir constants-label K ρfit
using CairoMakie
outdir = ARGS[1]
label = ARGS[2]
Kp = ARGS[3]
ρfit = ARGS[4]
rows(f) = [split(l, ",") for l in readlines(joinpath(outdir, f))[2:end]]
ink = "#e8e8e8"
soft = "#9a9a9a"
arms = [
    ("plain", "plain (κ = 0)", "#ff8a80", :solid),
    ("κ=1.0", "κ = 1.0", "#ffd180", :solid),
    ("κ=1.344", "κ = 1.344", "#fff59d", :solid),
    ("κ=1.7", "κ = 1.7", "#b9f6ca", :solid),
    ("κ=2.0", "κ = 2.0", "#84ffff", :solid),
    ("κ=2.41", "κ = 2.41", "#82b1ff", :solid),
    ("κ=3.0", "κ = 3.0", "#b388ff", :solid),
    ("s=-ψ10", "s = −ψ₁₀ = Zσ − ξ/2", "#ffffff", :dash),
    ("s=2.465σ-1.121", "s = 2.465σ − 1.121", "#f8bbd0", :dot),
]
fig = Figure(; size = (1500, 640), backgroundcolor = :transparent, fontsize = 17)
axkw = (;
    backgroundcolor = :transparent,
    yscale = log10,
    xgridcolor = (soft, 0.25),
    ygridcolor = (soft, 0.25),
    bottomspinecolor = soft,
    leftspinecolor = soft,
    topspinevisible = false,
    rightspinevisible = false,
    xtickcolor = soft,
    ytickcolor = soft,
    xticklabelcolor = ink,
    yticklabelcolor = ink,
    xlabelcolor = ink,
    ylabelcolor = ink,
    titlecolor = ink,
    titlealign = :left,
)
ax1 = Axis(fig[1, 1]; xlabel = "ρ", ylabel = "largest term / max|Φ|", title = "Cancellation, physical state (fitted constants, k ≤ 48)", axkw...)
c = rows("cancel.csv")
for (key, lab, col, ls) in arms
    # keep the points whose largest term sits well below the top order (not set by the noisy top constants)
    r = [x for x in c if x[1] == label && x[2] == key && parse(Int, x[7]) <= 40]
    isempty(r) && continue
    scatterlines!(ax1, parse.(Float64, getindex.(r, 3)), parse.(Float64, getindex.(r, 4)); color = col, linestyle = ls, linewidth = 2.5, markersize = 9, label = lab)
end
floor_ = [x for x in c if x[1] == label && x[2] == "κ=2.41" && parse(Float64, x[3]) <= 5]
lines!(ax1, parse.(Float64, getindex.(floor_, 3)), parse.(Float64, getindex.(floor_, 11)); color = soft, linestyle = :dashdot, linewidth = 2, label = "log sectors: max |F_p logᵖρ| / max|Φ|")
ax2 = Axis(fig[1, 2]; xlabel = "ρ", ylabel = "max|series − reference| / max|ψ|", title = "Extrapolation: K = $Kp, constants fitted on ρ ≤ $ρfit", axkw...)
e = rows("extrap.csv")
for (key, lab, col, ls) in arms
    r = [x for x in e if x[1] == key && x[2] == Kp && x[3] == ρfit && x[4] == "d64"]
    isempty(r) && continue
    scatterlines!(ax2, parse.(Float64, getindex.(r, 6)), parse.(Float64, getindex.(r, 8)); color = col, linestyle = ls, linewidth = 2.5, markersize = 9)
end
vlines!(ax2, [parse(Float64, ρfit)]; color = soft, linestyle = :dash)
text!(ax2, parse(Float64, ρfit), 1e-7; text = " fit region ends", color = soft, align = (:left, :bottom), fontsize = 15)
Legend(fig[2, 1:2], ax1; framevisible = false, labelcolor = ink, backgroundcolor = :transparent, orientation = :horizontal, nbanks = 2)
save(joinpath(outdir, ARGS[5]), fig; px_per_unit = 2)
