# Cancellation in the plain and dressed series of the physical state, for given free constants.
# The constants come from fits (fits.jl); the sum Φ = exp(ρ s)Ψ comes from the Hylleraas
# reference, so only the terms depend on the fitted constants.
# usage: julia -t 8 --project=. cancel.jl responses.jls hylleraas.jls outdir
include("common.jl")
D = deserialize(ARGS[1])
href = load_reference(ARGS[2])
outdir = ARGS[3]
fits = deserialize(joinpath(outdir, "fits.jls")).fits
angs = D.angs
ψ = Dict(kp => reduce(hcat, [get(F, kp, zeros(T, length(angs))) for F in [D.base; D.resp]]) for kp in keys(D.base))
ρs = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
Ref = reference_table(href, ρs, angs)
fmt(x) = @sprintf("%.1e", x)

# state: plain coefficients at the sample angles for one set of constants, orders ≤ K
function state(key)
    f = fits[key]
    K = key[2]
    Dict((k, p) => ψ[(k, p)][:, f.cols] * f.c for k = 0:K for p = 0:k÷2), K
end
# per order: T_k = max over p and angles of |φ_kp| ρ^k |log ρ|^p, and the same weighted by exp(-ρ s)
function terms(φ, s, K, ρ)
    lg = abs(log(T(ρ)))
    t = [maximum(abs.(φ[(k, p)]) .* (T(ρ)^k * lg^p) for p = 0:k÷2) for k = 0:K]
    [maximum(x) for x in t], [maximum(exp.(-T(ρ) .* s) .* x) for x in t], t
end
function measure(φ, s, K, ρ, Ψ)
    Tk, Tw, t = terms(φ, s, K, ρ)
    Φ = exp.(T(ρ) .* s) .* Ψ
    mΦ = maximum(abs, Φ)
    C = maximum(Tk) / mΦ
    CΨ = maximum(Tw) / maximum(abs, Ψ)
    Cpt = maximum(maximum(x[i] for x in t) / abs(Φ[i]) for i in eachindex(Φ))
    last = findlast(>(1e-16 * mΦ), Tk)
    # logs summed within each order: terms ρ^k Σ_p log^p(ρ) φ_kp
    lg = log(T(ρ))
    Sk = [maximum(abs, sum(φ[(k, p)] .* lg^p for p = 0:k÷2)) * T(ρ)^k for k = 0:K]
    # orders summed within each log power: F_p = Σ_k ρ^k φ_kp, times log^p
    Fp = [maximum(abs, sum(φ[(k, p)] .* T(ρ)^k for k = 2p:K)) * abs(lg)^p for p = 0:K÷2]
    (;
        C = Float64(C),
        CΨ = Float64(CΨ),
        Cpt = Float64(Cpt),
        kpeak = argmax(Tk) - 1,
        K16 = last,
        Ck = Float64(maximum(Sk) / mΦ),
        kpeak2 = argmax(Sk) - 1,
        CF = Float64(maximum(Fp) / mΦ),
        ppeak = argmax(Fp) - 1,
    )
end

keys_used = [k for k in [("plain", 32, 2.0, "d64"), ("κ=2.0", 32, 2.0, "d64"), ("plain", 40, 2.5, "d64"), ("plain", 48, 3.0, "d64"), ("κ=2.0", 48, 3.0, "d64"), ("s=-ψ10", 48, 3.0, "d64")] if haskey(fits, k)]

println("== size of the plain coefficients max_{p,Ω}|ψ_kp| for different sets of fitted constants ==")
states = [state(k) for k in keys_used]
bare = Dict(kp => v[:, 1] for (kp, v) in ψ)
@printf("%3s %10s", "k", "bare")
for k in keys_used
    @printf(" %22s", "$(k[1]) K$(k[2]) ρ$(k[3]) $(k[4])")
end
println()
for k = 0:2:D.K
    @printf("%3d %10.2e", k, Float64(maximum(maximum(abs, bare[(k, p)]) for p = 0:k÷2)))
    for (st, K) in states
        k <= K ? @printf(" %22.3e", Float64(maximum(maximum(abs, st[(k, p)]) for p = 0:k÷2) / abs(st[(0, 0)][1]))) : @printf(" %22s", "")
    end
    println()
end

open(joinpath(outdir, "cancel.csv"), "w") do io
    println(io, "constants,arm,rho,C,CPsi,Cpt,kpeak,K16,Ck,kpeak_logsummed,CF,ppeak")
    for (key, (st, K)) in zip(keys_used, states)
        println("\n== constants from fit $(key): terms of orders k ≤ $K ==")
        println("columns per ρ: C = max term / max|Φ|  [C_Ψ = max exp(-ρs)·term / max|Ψ|]  (k of the largest term; last order with a term > 1e-16 max|Φ|)")
        for (name, sfun) in ARMS
            s = [sfun(a, t) for (a, t) in angs]
            φ = cauchy_rows(st, s, K)
            @printf("%-18s", name)
            for (m, ρ) in enumerate(ρs)
                r = measure(φ, s, K, ρ, Ref[:, m])
                println(io, join(("$(key[1]) K$(key[2]) rhofit$(key[3]) $(key[4])", name, ρ, r.C, r.CΨ, r.Cpt, r.kpeak, r.K16 == K + 1 ? ">$K" : r.K16 - 1, r.Ck, r.kpeak2, r.CF, r.ppeak), ","))
                @printf(" | %s [%s] (%d; %s)", fmt(r.C), fmt(r.CΨ), r.kpeak, r.K16 == K + 1 ? ">$K" : string(r.K16 - 1))
            end
            println()
        end
    end
    # toy model: no e-e repulsion, Ψ = exp(-Zρσ), φ_k = (s - Zσ)^k/k!
    println("\n== toy model (exact coefficients, orders ≤ 250) ==")
    for (name, sfun) in ARMS
        s = [sfun(a, t) for (a, t) in angs]
        σ = [σf(a, t) for (a, t) in angs]
        φ = Dict{Tuple{Int,Int},Vector{T}}()
        x = ones(T, length(angs))
        for k = 0:250
            φ[(k, 0)] = x
            for p = 1:k÷2
                φ[(k, p)] = zeros(T, length(angs))
            end
            x = x .* (s - Zn * σ) ./ (k + 1)
        end
        @printf("%-18s", name)
        for ρ in ρs
            r = measure(φ, s, 250, ρ, exp.(-Zn * T(ρ) .* σ))
            println(io, join(("toy", name, ρ, r.C, r.CΨ, r.Cpt, r.kpeak, r.K16 - 1, r.Ck, r.kpeak2, r.CF, r.ppeak), ","))
            @printf(" | %s [%s] (%d; %d)", fmt(r.C), fmt(r.CΨ), r.kpeak, r.K16 - 1)
        end
        println()
    end
end
