# Optional read-only comparison to package formulas; not used to obtain constants.
include("x32_check.jl")
using FockExpansion
setprecision(BigFloat,384)
P=big(π)
max_chi=big(0); max_raw=big(0)
for (aa,tt) in (("0.37","0.29"),("0.8","1.2"),("1.4","2.6"),("1.9","0.6"),("2.8","2.4"))
    a=parse(BigFloat,aa); t=parse(BigFloat,tt); v=sin(a)*cos(t)
    ch,C=chi_atoms(a,v)
    global max_chi=max(max_chi,abs(ch-FockExpansion.chi(a,cos(t))))
    y0=4cos(a)^2-1; y2=sin(a)^2*(3cos(t)^2-1)/2
    raw_repo=FockExpansion.psi41_z2(a,t)-FockExpansion.PSI41_Z2_PURE[1]*y0-FockExpansion.PSI41_Z2_PURE[2]*y2
    global max_raw=max(max_raw,abs(psi41_raw(a,v,C)-raw_repo))
end
println("chi transcription vs package max error = ",max_chi)
println("raw psi41 transcription vs package max error = ",max_raw)
@assert max_chi<big"1e-100" && max_raw<big"1e-100"

# Reproduce the exact Float64 sqrt(2) conversion in phase9/x19_purity.jl:12.
# The quadrature geometry and the Y's retain their exact BigFloat values.
xx,ww=gaussleg(48)
legacy=zeros(BigFloat,2); corrected=zeros(BigFloat,2)
for i=1:48,j=1:48
    a=P*(2+xx[i]+xx[j])/4; beta=P*(2-xx[i]+xx[j])/4
    truev=cos(beta)
    legacy_xi=BigFloat(sqrt(2))*sin(beta/2)
    legacyv=1-legacy_xi^2
    _,C=chi_atoms(a,truev); _,Cl=chi_atoms(a,legacyv)
    f=psi41_raw(a,truev,C); fl=psi41_raw(a,legacyv,Cl)
    ys=(4cos(a)^2-1,(cos(a)^2+3truev^2-1)/2)
    w=ww[i]*ww[j]*sin(a)*sin(beta)*P^2/8
    for l=1:2
        corrected[l]-=w*ys[l]*f
        legacy[l]-=w*ys[l]*fl
    end
end
for l=1:2
    norm=l==1 ? P : P/8
    corrected[l]/=norm; legacy[l]/=norm
end
_,shift_forms=closed_constants()
println("corrected shifts = ",corrected)
println("legacy shifts = ",legacy)
println("legacy minus stored = ",legacy-collect(FockExpansion.PSI41_Z2_PURE))
println("corrected minus forms = ",corrected-shift_forms)
println("stored minus corrected = ",collect(FockExpansion.PSI41_Z2_PURE)-corrected)
@assert maximum(abs.(legacy-collect(FockExpansion.PSI41_Z2_PURE)))<big"1e-47"
@assert maximum(abs.(corrected-shift_forms))<big"1e-70"
println("PASS: transcription checks and Float64 sqrt(2) diagnosis")
