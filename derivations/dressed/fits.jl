# Extrapolation experiment: fit the free constants on ρ ≤ ρfit (as ../radius/fit.jl) with the
# plain and the dressed truncations, and compare with the Hylleraas reference further out.
# usage: julia -t 8 --project=. fits.jl responses.jls hylleraas.jls outdir [number of fit angles]
include("common.jl")
D = deserialize(ARGS[1])
href = load_reference(ARGS[2])
outdir = ARGS[3]
angs = D.angs
nf = 1 + length(D.frees)
ψ = Dict(kp => reduce(hcat, [get(F, kp, zeros(T, length(angs))) for F in [D.base; D.resp]]) for kp in keys(D.base))
fitrows = 1:parse(Int, get(ARGS, 4, "100"))   # 100: the angles of ../radius/fit.jl; 500: all sample angles
ρeval = [0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0]
configs = filter(c -> c[1] <= D.K, [(16, 1.0), (24, 1.5), (32, 1.5), (32, 2.0), (40, 2.5), (48, 2.0), (48, 3.0)])
Reval = reference_table(href, ρeval, angs)
fitρ(ρfit) = collect(range(0.05, ρfit; length = 20))
Rfit = Dict(ρfit => reference_table(href, fitρ(ρfit), angs[fitrows]) for ρfit in unique(last.(configs)))
columns(K) = [1; [j + 1 for j in eachindex(D.frees) if D.frees[j][1] <= K]]

# 2-norm condition number of an upper-triangular factor, by power and inverse iteration
function cond2(R)
    v = ones(T, size(R, 2))
    u = copy(v)
    smax = zero(T)
    smin = zero(T)
    for _ = 1:100
        v = R' * (R * v)
        smax = sqrt(norm(v))
        v /= norm(v)
        u = R \ (R' \ u)
        smin = 1 / sqrt(norm(u))
        u /= norm(u)
    end
    Float64(smax / smin)
end

fits = Dict{Any,Any}()
open(joinpath(outdir, "extrap.csv"), "w") do io
    println(io, "arm,K,rhofit,solver,cond,rho,err100,err500")
    for (name, sfun) in ARMS
        s = [sfun(a, t) for (a, t) in angs]
        t0 = time()
        φ = cauchy_rows(ψ, s, D.K)
        @printf("\n== %s ==  (product %.0f s)\n", name, time() - t0)
        for (K, ρfit) in configs
            cols = columns(K)
            A = reduce(vcat, [series(φ, s, K, ρ, fitrows, cols) for ρ in fitρ(ρfit)])
            b = vec(Rfit[ρfit])
            nrm = [norm(A[:, j]) for j in axes(A, 2)]
            As = A ./ nrm'
            F = qr(As)
            cnd = cond2(F.R)
            sols = Dict("d64" => (F \ b) ./ nrm, "f64" => T.(Float64.(As) \ Float64.(b)) ./ nrm)
            for (solver, c) in sols
                fits[(name, K, ρfit, solver)] = (; cols, c)
                res = Float64(norm(A * c - b) / norm(b))
                @printf("K=%d ρfit=%.1f %s cond=%.1e ncol=%d rel.resid=%.1e a21=%.9f |", K, ρfit, solver, cnd, length(cols), res, Float64(c[2] / c[1]))
                for (m, ρ) in enumerate(ρeval)
                    d = abs.(series(φ, s, K, ρ, 1:length(angs), cols) * c - Reval[:, m])
                    e100 = Float64(maximum(d[fitrows]) / maximum(abs, Reval[fitrows, m]))
                    e500 = Float64(maximum(d) / maximum(abs, Reval[:, m]))
                    println(io, join((name, K, ρfit, solver, cnd, ρ, e100, e500), ","))
                    @printf(" %.1e", e500)
                end
                println()
            end
        end
        flush(stdout)
    end
end
serialize(joinpath(outdir, "fits.jls"), (; fits, ρeval, Reval))
