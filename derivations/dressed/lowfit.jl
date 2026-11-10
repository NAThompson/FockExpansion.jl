# Few free constants: keep the dressed free constants b_kl only for k ≤ kc and set the higher
# ones to zero (in the dressed sense: the Y_kl part of φ_k0 vanishes), while the chain itself
# runs to order K. If dressing moved the physics into the driven part of the series, a small
# kc would be enough and the truncation would extrapolate.
# usage: julia -t 8 --project=. lowfit.jl hylleraas.jls outdir dressed_responses.jls ...
include("common.jl")
href = load_reference(ARGS[1])
outdir = ARGS[2]
ρeval = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0]
fitρ(ρfit) = collect(range(0.05, ρfit; length = 20))
open(joinpath(outdir, "lowfree.csv"), "w") do io
    println(io, "arm,kc,K,rhofit,ncol,resid,rho,err")
    for file in ARGS[3:end]
        D = deserialize(file)
        angs = D.angs
        sfun = only(f for (name, f) in ARMS if name == D.arm)
        s = [sfun(a, t) for (a, t) in angs]
        φ = Dict(kp => reduce(hcat, [get(F, kp, zeros(T, length(angs))) for F in [D.base; D.resp]]) for kp in keys(D.base))
        Reval = reference_table(href, ρeval, angs)
        println("\n== $(D.arm), n = $(D.n) ==")
        for ρfit in (1.0, 2.0, 3.0)
            b = vec(reference_table(href, fitρ(ρfit), angs))
            for kc in (4, 8, 12, 16), K in (16, 24, 32, 40)
                (kc <= K <= D.K) || continue
                cols = [1; [j + 1 for j in eachindex(D.frees) if D.frees[j][1] <= kc]]
                A = reduce(vcat, [series(φ, s, K, ρ, 1:length(angs), cols) for ρ in fitρ(ρfit)])
                nrm = [norm(A[:, j]) for j in axes(A, 2)]
                c = (qr(A ./ nrm') \ b) ./ nrm
                res = Float64(norm(A * c - b) / norm(b))
                @printf("ρfit=%.1f kc=%2d K=%2d ncol=%2d resid=%.1e c2/c1=%.7f |", ρfit, kc, K, length(cols), res, Float64(c[2] / c[1]))
                for (m, ρ) in enumerate(ρeval)
                    e = Float64(maximum(abs, series(φ, s, K, ρ, 1:length(angs), cols) * c - Reval[:, m]) / maximum(abs, Reval[:, m]))
                    println(io, join((D.arm, kc, K, ρfit, length(cols), res, ρ, e), ","))
                    @printf(" %.1e", e)
                end
                println()
            end
        end
        flush(stdout)
    end
end
