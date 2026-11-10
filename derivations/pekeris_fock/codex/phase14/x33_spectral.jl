# Independent reference for all five requested pure inverses.
# Serial, 256-bit, no package writes. Run from any working directory.
include(joinpath(@__DIR__, "..", "..", "claude9", "psi40_big.jl"))
setprecision(BigFloat, 256)
function main(n, out)
    g=SGrid(BigFloat,n);o=SOps(g,32);H=sharmonics(g,4)
    P=BigFloat(pi)
    Y0=4cos.(g.α).^2 .- 1;Y2=(3cos.(g.β).^2 .-sin.(g.α).^2)./2
    norm0=sip(g,Y0,Y0);norm2=sip(g,Y2,Y2)
    src=[zeros(BigFloat,n,n) for _ in 1:5]
    for i in 1:n,j in 1:n
        a,b=g.α[i,j],g.β[i,j]
        s=sin(a);v=cos(b);theta=acos(clamp(v/s,-1,1))
        # Extract charge coefficients algebraically by four evaluations.
        ff(z)=FockExpansion.classical(a,b,BigFloat(z))
        z0=ff(0);z1=ff(1);zm=ff(-1);z2=ff(2)
        e3=-(cos(a/2)+sin(a/2))*(2+5s)/36
        d1=(z1-zm)/2-e3;d2=(z1+zm)/2-z0
        # A separate consistency control on the polynomial extraction.
        abs(z2-(z0+2*d1+4*d2+8*e3))<big"1e-70" || error("charge extraction: $(z2-(z0+2*d1+4*d2+8*e3)) at $a $b")
        xi=sqrt(2)*sin(b/2);sig=cos(a/2)+sin(a/2)
        v0=1/xi;v1=2sig/s
        for (k,x) in enumerate((v0*d1,v1*d1,v0*d2,v1*d2,FockExpansion.psi41_z2(a,theta)))
            src[k][i,j]=x
        end
    end
    sols=Matrix{BigFloat}[]
    open(out,"w") do io
        println(io,"# n=",n," bits=",precision(BigFloat)," columns: alpha theta u v A1 A2 A3 A4 A5")
        for (k,hh) in enumerate(src)
            c0=sip(g,Y0,hh)/norm0;c2=sip(g,Y2,hh)/norm2
            println(io,"# source ",k," P4 ",c0," ",c2)
            push!(sols,ssolve(g,o,g.w.*(hh.-c0.*Y0.-c2.*Y2),H))
        end
        pts=((acos(BigFloat(1)/3),acos((BigFloat(1)/4)/sqrt(1-BigFloat(1)/9))),
             (big"0.7",big"1.1"),(big"1.2",big"2.1"),(big"2.3",big"2.0"))
        for (a,th) in pts
            vals=[interp(g,ss,a,th) for ss in sols]
            println(io,join((a,th,cos(a),sin(a)*cos(th),vals...)," "))
        end
        # Purity checks on the final interpolants, including the odd harmonic.
        for (k,ss) in enumerate(sols)
            println(io,"# purity ",k," ",join([sip(g,h,ss) for h in H]," "))
        end
    end
end
main(parse(Int,ARGS[1]),ARGS[2])
println("peak_rss_bytes=",Sys.maxrss())
