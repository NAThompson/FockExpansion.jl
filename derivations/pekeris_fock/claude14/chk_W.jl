# reference values of W and L (claude13 parts13) for the word-form check chk_W.py
include("../claude13/psi40_sectors.jl")
setprecision(BigFloat, 200)
open("ref_W.txt", "w") do io
    for (al, th) in ((big"0.7", big"1.1"), (big"1.9", big"2.3"), (big"1.2", big"0.4"), (big"2.6", big"2.9"))
        p = parts13(al, th)
        println(io, al, " ", th, " ", p.W, " ", p.L)
    end
end
