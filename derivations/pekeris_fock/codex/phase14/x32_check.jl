# Recompute all six constants independently of every spectral-chain routine.
# From derivations/pekeris_fock:
# OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --startup-file=no --project=../.. codex/phase14/x32_check.jl [--full]
include("x32_compute.jl")

function apery_zeta3()
    # zeta(3)=(5/2) sum_{n>=1} (-1)^(n-1)/(n^3 binomial(2n,n)).
    term=big(1)/2; total=term; n=1
    while true
        term*=-big(n)^3/(2*big(n+1)^2*(2n+1))
        total+=term; n+=1
        abs(term)<eps(BigFloat)/100 && return 5total/2
        n>10000 && error("Apéry series failed to converge")
    end
end

function closed_constants()
    P=big(π); G=BigFloat(Base.MathConstants.catalan); L=log(big(2)); T=apery_zeta3()
    c=zeros(BigFloat,2,3)
    c[1,1]=(206-71P-2P^2)/(8640P)
    c[2,1]=(416-152P-8P^2+9P^3)/(8640P)
    c[1,2]=(-31664+7072P-400P^2-120P^3+45P^4-6720P*L+1920P^2*L+26880G-5760P*G+8400T)/(129600P^2)
    c[2,2]=(-13432+1956P+535P^2-90P^3-45P^4-3360P*L+960P^2*L+13440G-2880P*G+4200T)/(16200P^2)
    c[1,3]=(88-84P+3P^3+48P*G-42T)/(2160P)
    c[2,3]=(3668-2454P+144P^2+15P^3+1728P*L-2304G+240P*G-210T)/(10800P)
    shifts=[(-638+99P+110P^2+1200G-600P*G)/(16200P^2),
            (-1238+219P+200P^2+1200G-600P*G)/(4050P^2)]
    c,shifts
end

function check_all(;full=false)
    bits=full ? 1024 : 640
    ns=full ? (192,224) : (96,128)
    threshold=full ? big"1e-285" : big"1e-135"
    previous=nothing; previous_shifts=nothing
    for n in ns
        values,controls,shifts=evaluate(n,bits)
        exact,shift_forms=closed_constants()
        residuals=abs.(values-exact)
        shift_residuals=abs.(shifts-shift_forms)
        norm_error=maximum(abs.(controls[:,1]-[big(π),big(π)/8]))
        control_error=maximum(abs.(controls[:,2:6]))
        println("closed-form absolute residuals = ",residuals)
        println("shift closed-form absolute residuals = ",shift_residuals)
        @assert maximum(residuals)<threshold
        @assert maximum(shift_residuals)<threshold
        @assert norm_error<threshold
        @assert control_error<threshold
        if previous!==nothing
            delta=maximum(abs.(values-previous))
            shift_delta=maximum(abs.(shifts-previous_shifts))
            println("refinement max absolute difference = ",delta)
            println("shift refinement max absolute difference = ",shift_delta)
            @assert delta<threshold && shift_delta<threshold
        end
        previous=values; previous_shifts=shifts
    end
    println("PASS: six constants, two purity shifts, sphere norms, four elementary self-adjoint controls per harmonic, psi20 purity, refinement")
    println("Status: quadratures VERIFIED; closed forms CONJ (these checks are not an analytic evaluation proof).")
    println("peak resident bytes = ",Sys.maxrss())
end

if abspath(PROGRAM_FILE)==@__FILE__
    @time check_all(full="--full" in ARGS)
end
