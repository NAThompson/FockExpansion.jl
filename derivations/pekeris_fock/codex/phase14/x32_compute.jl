# Independent self-adjoint quadrature, not a spectral hierarchy solve.
# julia --startup-file=no --project=../.. codex/phase14/x32_compute.jl 64 320
using ClausenFunctions: cl2
using Printf

function gaussleg(n, ::Type{T}=BigFloat) where T
    xx=zeros(T,n); ww=zeros(T,n)
    for j=1:cld(n,2)
        z=cos(T(π)*(T(j)-T(1)/4)/(T(n)+T(1)/2))
        for it=1:100
            p=one(T); p0=zero(T)
            for k=1:n
                p,p0=((2k-1)*z*p-(k-1)*p0)/k,p
            end
            dp=n*(z*p-p0)/(z*z-1); dz=p/dp; z-=dz
            abs(dz)<eps(T)*4 && break
        end
        p=one(T); p0=zero(T)
        for k=1:n
            p,p0=((2k-1)*z*p-(k-1)*p0)/k,p
        end
        dp=n*(z*p-p0)/(z*z-1)
        xx[j]=-z; xx[n+1-j]=z
        ww[j]=ww[n+1-j]=2/((1-z*z)*dp*dp)
    end
    xx,ww
end

# A(t)=pi-acos(t); use the known angle for endpoint stability.
q3(t,angle) = -(5t+1)*sqrt(1-t)/12 + (big(π)-angle)*(4t*t+2t-1)/(20sqrt(1+t))
b3(t,angle) = -(7t+10)*sqrt(1-t)/(240(1+t)^2) + (big(π)-angle)*(4t*t+10t+7)/(80(1+t)^(big(5)/2))

function chi_atoms(a,v)
    P=big(π); x=min(a,P-a); s=sin(x); c=cos(x)
    mu=v/s; sig=sqrt(1+s); xi=sqrt(1-v); g=sqrt(1-v*v); be=asin(v)
    # Same mathematical formula as the published chi, independently transcribed.
    xm=x-be; xp=x+be
    C=2be*log(s/(g+c))+xp*log(1+mu)-xm*log(1-mu)-cl2(xm)-cl2(P-xm)+cl2(P-xp)+cl2(xp)
    h=-(3P+10-16BigFloat(Base.MathConstants.catalan))/(24P)
    chi=(g+s-2sig*xi)/6+(-2P*v*log(sig+xi)+P*c*log((c+sig*xi)^2/(sig^2*(g+c)))+2g*be+c*C)/(6P)+h*v
    chi,C
end
chi_independent(a,v)=first(chi_atoms(a,v))

function psi41_raw(a,v,C)
    P=big(π); x=min(a,P-a); s=sin(x); c=cos(x)
    xi=sqrt(1-v); sig=sqrt(1+s); d=sqrt(1-s)
    eta=sqrt(1+v); g=sqrt(1-v*v); be=asin(v); k=(P-2)/P
    U=C+P*log((d+xi)^2/(g+c))
    (5P^2-3P-14)/(360P^2)+k*(xi*sig*(36+40s-60xi^2)-20s*v-28s*c)/360+
    7k/(45P)*s*c*x+k/18*(3-2s^2-4xi^2+2xi^4)*log(sig+xi)-7k/(90P)*c*v*U-7k/(45P)*xi*v*eta*(be+P/2)
end

function evaluate(n,bits)
    setprecision(BigFloat,bits)
    P=big(π); rt=sqrt(big(2)); xx,ww=gaussleg(n)
    sums=zeros(BigFloat,2,3)
    controls=zeros(BigFloat,2,6)
    shifts=zeros(BigFloat,2); p20harm=zero(BigFloat)
    for i=1:n, j=1:n
        X=P*xx[i]/2; Y=P+P*xx[j]/2
        a=(X+Y)/2; beta=(Y-X)/2
        u=cos(a); v=cos(beta); s=sin(a)
        xi=sqrt(1-v); sig=sqrt(1+s)
        v0=1/xi; v1=2sig/s
        chi,C=chi_atoms(a,v)
        p20=(big(1)/12,chi-sig*xi/3-(P+4)*v/(9P),big(1)/3+s/2)
        p31=((P-2)*xi*(5xi^2-6)/(36P),(P-2)*sig*v/(6P))
        h0=-2v0*p20[1]
        h1=10p31[1]-2v0*p20[2]+2v1*p20[1]
        h2=10p31[2]-2v0*p20[3]+2v1*p20[2]
        h3=2v1*p20[3]
        Hv=u*u-(1-v*v)/3; Hu=v*v-(1-u*u)/3
        Qv=q3(v,beta); Bv=b3(v,beta)
        Qu=q3(u,a)+q3(-u,P-a); Bu=b3(u,a)+b3(-u,P-a)
        ga=(-Qv/3+4Hv*Bv,Qv/3+Hv*Bv/2)
        gb=(rt*Qu,3rt*Hu*Bu/2)
        yy=(4u*u-1,(u*u+3v*v-1)/2)
        psi42=(P-2)*(5P-14)/(180P^2)*(1-2*(1-u*u-v*v))
        w=ww[i]*ww[j]*P^2/8*sin(a)*sin(beta)
        # Direct elementary sectors of psi30 at E=a21=0.
        p30_0=xi*(1+2v)/72; p30_3=-sig*(2+5s)/36
        raw41=psi41_raw(a,v,C)
        p20harm+=w*v*p20[2]
        for l=1:2
            sums[l,1]+=w*(ga[l]*h1-gb[l]*h0)
            sums[l,2]+=w*(ga[l]*h2-gb[l]*h1-yy[l]*psi42)
            sums[l,3]+=w*(ga[l]*h3-gb[l]*h2)
            controls[l,1]+=w*yy[l]^2
            controls[l,2]+=w*(ga[l]*h0-yy[l]*v0*p30_0)
            controls[l,3]+=w*(gb[l]*h0-yy[l]*v1*p30_0)
            controls[l,4]+=w*(ga[l]*h3-yy[l]*v0*p30_3)
            controls[l,5]+=w*(gb[l]*h3-yy[l]*v1*p30_3)
            shifts[l]-=w*yy[l]*raw41
        end
    end
    for l=1:2
        sums[l,:]./=6*(l==1 ? P : P/8)
    end
    println("n=$n bits=$bits")
    for l=1:2, k=1:3
        println("c",l==1 ? 0 : 2,"_",k," = ",sums[l,k])
    end
    println("norm errors = ",controls[:,1]-[P,P/8])
    println("self-adjoint elementary controls = ",controls[:,2:5])
    println("p20 pure harmonic control = ",p20harm)
    controls[1,6]=p20harm
    for l=1:2
        shifts[l]/=(l==1 ? P : P/8)
        println("shift",l==1 ? 0 : 2," = ",shifts[l])
    end
    sums,controls,shifts
end

if abspath(PROGRAM_FILE)==@__FILE__
    n=length(ARGS)>0 ? parse(Int,ARGS[1]) : 48
    bits=length(ARGS)>1 ? parse(Int,ARGS[2]) : 320
    @time evaluate(n,bits)
    println("peak resident bytes = ",Sys.maxrss())
end
