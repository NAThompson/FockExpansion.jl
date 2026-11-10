# reference values of FockExpansion.classical(alpha, p0, Z), p0 = acos(sin(alpha) cos(theta)), Z = 1, 2, 3 (BigFloat)
using FockExpansion
setprecision(BigFloat, 200)
open("ref_classical.txt", "w") do io
    for (al, th) in ((big"0.7", big"1.1"), (big"1.9", big"2.3"), (big"1.2", big"0.4"))
        p0 = acos(sin(al) * cos(th))
        println(io, al, " ", p0, " ", join([string(FockExpansion.classical(al, p0, BigFloat(Z))) for Z in 1:3], " "))
    end
end
