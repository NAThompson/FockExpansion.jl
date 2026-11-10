# closed13.jl against the 256-bit spectral data d80.txt: fit the two Y4 constants, report the residual.
include("closed13.jl")
using Printf
setprecision(BigFloat, 256)
rows = [parse.(BigFloat, split(l)) for l in eachline(joinpath(@__DIR__, "d80.txt")) if !startswith(l, "#")]
P = [parts13(r[1], r[2]) for r in rows]
M = [getproperty(p, y) for p in P, y in (:Y40, :Y42)]
for k = 1:6
    y = [r[2+k] for r in rows] - [F13_raw(k, p) for p in P]
    c = M \ y
    @printf("F%d  a = %.45f  b = %.45f  max resid %.2e\n", k, c[1], c[2], Float64(maximum(abs.(y - M * c))))
end
