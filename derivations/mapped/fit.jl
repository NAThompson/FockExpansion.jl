# Decay fit over maps, prefactors, windows and numbers of constants, for one stage of
# coefficient data. usage: julia -t 8 --project=../matching fit.jl tag [quick|constants [kmin]|robust]
include("decay.jl")
function fit_table(tag; settings)
    d = loadstage(tag)
    m = matched(40)
    aref = Dict(zip(m.frees, Float64.(m.a)))
    @printf(
        "stage %s: E nodes %s, n = %d, K = %s, constants k ≤ %d (%d), nodes %d, N = %d\n",
        tag,
        string(Float64.(d.Es)),
        d.n,
        string(d.Ks),
        d.kfree,
        length(d.frees),
        length(d.φ),
        d.N
    )
    println(
        "reference: E_ref = $EREF, a21 = $A21REF; matched (l ≤ 40) E - E_ref = ",
        m.E - EREF,
    )
    println(
        "   c  s     γ      window   kfree  K  |  E*          E* - E_ref     R(E*)     S         R/S     | a21              a21 - ref | max rel dev of constants from matched: k≤4  k≤8  k≤16 k≤24 | cond  (nodes)",
    )
    out = Any[]
    lk = ReentrantLock()
    Threads.@threads :dynamic for st in settings
        (; ic, s, win, kfree, K) = st
        γ = get(st, :γ, 0.0)
        nodes = get(st, :nodes, :all)
        r = decay_fit(
            d;
            K,
            ic,
            s,
            γ,
            win,
            kfree,
            nodes = nodes == :all ? eachindex(d.φ) :
                    nodes == :odd ? (1:2:length(d.φ)) : (2:2:length(d.φ)),
        )
        a = Dict(zip(r.frees, Float64.(r.sol.a)))
        Mx = Float64.(at(r.fam, r.E)[:, 2:end] ./ r.sol.sc')
        sv = svdvals(Mx)
        cnd = sv[1] / sv[end]
        dev(kc) = maximum(
            abs(a[f] - aref[f]) / abs(aref[f]) for f in r.frees if f[1] <= kc;
            init = 0.0,
        )
        line =
            @sprintf(
                "%4.1f  %-5s %+.3f %2d:%-2d   %2d    %2d | %.15f %+.3e%s  %.2e  %.2e  %.1e | %.14f %+.2e | %.1e %.1e %.1e %.1e | %.1e",
                d.cs[ic],
                string(s),
                γ,
                first(win),
                last(win),
                kfree,
                K,
                Float64(r.E),
                Float64(r.E - EREF),
                r.edge ? "!" : " ",
                Float64(r.R),
                Float64(r.S),
                Float64(r.R / r.S),
                a[(2, 1)],
                a[(2, 1)] - A21REF,
                dev(4),
                dev(8),
                dev(16),
                dev(24),
                cnd
            ) *
            "  " *
            string(get(st, :nodes, :all))
        lock(lk) do
            push!(out, (st, line, r.E, r.sol.a, r.frees))
        end
    end
    order = Dict(st => i for (i, st) in enumerate(settings))
    sort!(out; by = o -> order[o[1]])
    foreach(o -> println(o[2]), out)
    out
end
if abspath(PROGRAM_FILE) == @__FILE__()
    tag = ARGS[1]
    S = NamedTuple[]
    d0 = loadstage(tag)
    Kmax = maximum(d0.Ks)
    wins = [n:(n+10) for n = 10:10:(d0.N-10)]
    mode = length(ARGS) > 1 ? ARGS[2] : "full"
    if mode == "quick"
        for ic in eachindex(d0.cs), γ in (0.0, GAMMA), win in wins
            push!(S, (; ic, s = :dir, γ, win, kfree = d0.kfree, K = Kmax))
        end
    elseif mode == "robust"
        # the most sensitive windows whose residual is at the floor, varied one thing at a time
        for (ic, win) in ((1, 70:80), (2, 40:50), (2, 30:40), (3, 20:30), (4, 10:20))
            base = (; ic, s = :dir, γ = GAMMA, win, kfree = d0.kfree, K = Kmax)
            push!(S, base)
            push!(S, merge(base, (; γ = 0.0)))
            push!(S, merge(base, (; s = :k1)))
            push!(S, merge(base, (; K = minimum(d0.Ks))))
            push!(S, merge(base, (; kfree = d0.kfree - 4)))
            push!(S, merge(base, (; nodes = :odd)))
            push!(S, merge(base, (; nodes = :even)))
            push!(S, merge(base, (; win = first(win):(first(win)+5))))
            push!(S, merge(base, (; win = (first(win)+5):last(win))))
            push!(S, merge(base, (; win = (first(win)-5):(last(win)-5))))
        end
    elseif mode == "constants"
        for ic in eachindex(d0.cs),
            win in wins,
            kfree = (length(ARGS)>2 ? parse(Int, ARGS[3]) : d0.kfree-8):4:d0.kfree

            push!(S, (; ic, s = :dir, γ = GAMMA, win, kfree, K = Kmax))
        end
    else
        for ic in eachindex(d0.cs), s in (:zero, :k1, :dir), γ in (0.0, GAMMA), win in wins
            s == :zero && γ != 0 && continue
            push!(S, (; ic, s, γ, win, kfree = d0.kfree, K = Kmax))
        end
        for ic in eachindex(d0.cs), win in wins[2:4], kfree in (12, 16, 20, 24, 28)
            push!(S, (; ic, s = :dir, γ = GAMMA, win, kfree, K = Kmax))
        end
        for ic in eachindex(d0.cs), win in wins[2:4]
            push!(S, (; ic, s = :dir, γ = GAMMA, win, kfree = d0.kfree, K = minimum(d0.Ks)))
        end
    end
    fit_table(tag; settings = S)
end
