include("closed_alg.jl")
setprecision(BigFloat, 256)
rows = [parse.(BigFloat, split(l)) for l in eachline("g96.txt") if !startswith(l, "#")]
println("max |A_i|          : ", [Float64(maximum(abs(r[2+i]) for r in rows)) for i = 1:4])
println("max |A_i - A_i^alg|: ", [Float64(maximum(abs(r[2+i] - A_alg(r[1], r[2])[i]) for r in rows)) for i = 1:4])
r = rows[1]; println(r[1], " ", r[2]); println.(r[3:6]); println.(A_alg(r[1], r[2]))
