# Build and store a Hylleraas reference (../radius/hylleraas.jl).
# usage: julia -t 4 reference.jl Ω ζ1 ζ2 out.jls      (14 1.6 6.0: N = 744, about 3 minutes)
include("../radius/hylleraas.jl")
using Serialization
setprecision(BigFloat, 320)
Ω = parse(Int, ARGS[1])
ζ = (parse(Float64, ARGS[2]), parse(Float64, ARGS[3]))
t = @elapsed h = hylleraas(Ω, ζ)
@printf("Ω=%d ζ=%s N=%d E-Eexact=%.2e (%.0f s)\n", Ω, ζ, length(h.idx), Float64(h.E - big"-2.903724377034119598311159245194"), t)
serialize(ARGS[4], h)
