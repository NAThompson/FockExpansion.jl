# Independent spectral references for the twelve extracted constant sectors.
# Only reference infrastructure is imported, not Claude's formulas.
include(joinpath(@__DIR__, "..", "..", "claude9", "psi40_big.jl"))
setprecision(BigFloat,256)
function constant_sources(a,b)
    P=BigFloat(pi); sig=cos(a/2)+sin(a/2); xi=sqrt(BigFloat(2))*sin(b/2)
    s=sin(a)
    d1=((9sig^3+8sig*xi^2-26sig+15xi^3-18xi)/72,
        -(9sig^3+8sig*xi^2-26sig+5xi^3-6xi)/18,
        xi*(xi^2-1)/36)
    d2=(sig*(16sig^2-31xi^2-1)/48,
        -sig*(16sig^2-61xi^2+29)/36,
        (16sig^3-4sig*xi^2-28sig-45xi^3+45xi)/576)
    [mult*z for (d,mult) in ((d1,1/xi),(d1,2sig/s),(d2,1/xi),(d2,2sig/s)) for z in d]
end
function main(n,out)
    g=SGrid(BigFloat,n);o=SOps(g,32);H=sharmonics(g,4)
    gram=[sip(g,a,b) for a in H,b in H]
    sources=[zeros(BigFloat,n,n) for k in 1:12]
    for i in 1:n,j in 1:n
        vals=constant_sources(g.α[i,j],g.β[i,j])
        for k in 1:12;sources[k][i,j]=vals[k];end
    end
    sols=Matrix{BigFloat}[]
    open(out,"w") do io
        println(io,"# n=",n," bits=",precision(BigFloat)," A1..A4: each [log2], [G/pi], [pi]")
        for (k,src) in enumerate(sources)
            coeff=gram\[sip(g,h,src) for h in H]
            projected=src-sum(c*h for (c,h) in zip(coeff,H))
            sol=ssolve(g,o,g.w.*projected,H);push!(sols,sol)
            println(io,"# source ",k," P4 ",join(coeff," "))
            println(io,"# purity ",k," ",join([sip(g,h,sol) for h in H]," "))
        end
        pts=((acos(BigFloat(1)/3),acos((BigFloat(1)/4)/sqrt(1-BigFloat(1)/9))),
             (big"0.7",big"1.1"),(big"1.2",big"2.1"),(big"2.3",big"2.0"))
        for (a,th) in pts
            println(io,join((a,th,cos(a),sin(a)*cos(th),[interp(g,sol,a,th) for sol in sols]...)," "))
        end
    end
end
main(parse(Int,ARGS[1]),ARGS[2])
println("peak_rss_bytes=",Sys.maxrss())
