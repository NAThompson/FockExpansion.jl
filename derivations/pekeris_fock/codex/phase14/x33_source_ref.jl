using FockExpansion
setprecision(BigFloat,320)
P=BigFloat(pi)
pts=((acos(BigFloat(1)/3),acos((BigFloat(1)/4)/sqrt(1-BigFloat(1)/9))),
     (big"0.7",big"1.1"),(big"1.2",big"2.1"),(big"2.3",big"2.0"))
for (a,th) in pts
    v=sin(a)*cos(th);b=acos(v);s=sin(a)
    ff(z)=FockExpansion.classical(a,b,BigFloat(z))
    d1=(ff(1)-ff(-1))/2+(cos(a/2)+sin(a/2))*(2+5s)/36
    d2=(ff(1)+ff(-1))/2-ff(0)
    xi=sqrt(1-v);sig=cos(a/2)+sin(a/2)
    vals=(d1,d2,d1/xi,2*sig*d1/s,d2/xi,2*sig*d2/s,FockExpansion.psi41_z2(a,th))
    println(join((a,th,cos(a),v,vals...)," "))
end
