# reference values of psi41^(2)pure (closed form, claude13) at the first data points of e80.txt
include("../claude13/psi40_sectors.jl")
setprecision(BigFloat, 256)
rows = [parse.(BigFloat, split(l)) for l in eachline("../claude13/e80.txt") if !startswith(l, "#")]
open("ref41.txt", "w") do io
    for r in rows[1:parse(Int, ARGS[1])]
        println(io, r[1], " ", r[2], " ", psi41_z2_pure(parts13(r[1], r[2])), " ", r[4])
    end
end
