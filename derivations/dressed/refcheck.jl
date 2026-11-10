# How far out is the Hylleraas reference trustworthy? Compare independent bases pointwise.
# usage: julia -t 4 --project=. refcheck.jl responses.jls ref_a.jls ref_b.jls ...
include("common.jl")
angs = deserialize(ARGS[1]).angs
ρs = [0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0]
tabs = [reference_table(load_reference(f), ρs, angs) for f in ARGS[2:end]]
# the eigenvectors are normalised to ⟨ψ|ψ⟩ = 1, so the tables are directly comparable
println("max_Ω |ψ_a - ψ_b| / max_Ω |ψ_a| against the first reference; last column: max_Ω|ψ_a|")
for (m, ρ) in enumerate(ρs)
    @printf("ρ=%.1f", ρ)
    for t in tabs[2:end]
        @printf("  %.1e", Float64(maximum(abs, t[:, m] - tabs[1][:, m]) / maximum(abs, tabs[1][:, m])))
    end
    @printf("   %.2e\n", Float64(maximum(abs, tabs[1][:, m])))
end
