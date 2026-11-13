# Energy and a21 from the decay condition against the number of constants.
#
# For every set of constants (all a_kl with k ≤ kfree) the window is chosen by a rule that
# does not use any reference: among all maps c and windows n1:n1+10 whose residual R(E*) is
# at the floor set by the physical coefficients (R < 1; unresolved constants show up as
# R ≫ 1) and whose minimum lies inside the energy bracket, take the one with the largest
# sensitivity S. usage: julia -t 8 --project=../matching best.jl > out_best.txt
include("decay.jl")
function best(stage, kfrees)
    d = loadstage(stage)
    rows = []
    for kfree in kfrees
        cand = [(ic, n:(n+10)) for ic in eachindex(d.cs) for n = 10:10:(d.N-10)]
        res = Vector{Any}(undef, length(cand))
        Threads.@threads :dynamic for q in eachindex(cand)
            ic, win = cand[q]
            r = decay_fit(d; ic, s = :dir, γ = GAMMA, win, kfree)
            M = Float64.(at(r.fam, r.E)[:, 2:end] ./ r.sol.sc')
            sv = svdvals(M)
            res[q] = (;
                ic,
                win,
                E = r.E,
                R = Float64(r.R),
                S = Float64(r.S),
                edge = r.edge,
                a21 = Float64(r.sol.a[1]),
                cond = sv[1] / sv[end],
                nc = length(r.sol.a),
            )
        end
        ok = [r for r in res if r.R < 1 && !r.edge]
        if isempty(ok)
            push!(rows, (; stage, kfree, nc = res[1].nc, found = false))
            continue
        end
        b = ok[argmax([r.S for r in ok])]
        push!(rows, (; stage, kfree, found = true, c = d.cs[b.ic], b...))
    end
    rows
end
if abspath(PROGRAM_FILE) == @__FILE__()
    rows = vcat(
        best("st1", [12, 16, 20]),
        best("st2", [20, 24, 28, 32]),
        best("st4", [32, 36, 40]),
    )
    println(
        "stage kfree constants |  c   window |  E*                   E* - E_ref   R(E*)     S        R/S    | a21               a21 - 0.47674787900 | cond",
    )
    open(joinpath(datadir(), "best.csv"), "w") do io
        println(io, "kfree,constants,dE,RS,stage")
        for r in rows
            if !r.found
                @printf(
                    "%-5s  %2d    %3d     | no window with R < 1 inside the bracket\n",
                    r.stage,
                    r.kfree,
                    r.nc
                )
                continue
            end
            @printf(
                "%-5s  %2d    %3d     | %3.1f  %2d:%-2d  | %.15f  %+.2e   %.2e  %.2e  %.1e | %.14f  %+.2e          | %.1e\n",
                r.stage,
                r.kfree,
                r.nc,
                r.c,
                first(r.win),
                last(r.win),
                Float64(r.E),
                Float64(r.E - EREF),
                r.R,
                r.S,
                r.R / r.S,
                r.a21,
                r.a21 - A21REF,
                r.cond
            )
            println(
                io,
                r.kfree,
                ",",
                r.nc,
                ",",
                abs(Float64(r.E - EREF)),
                ",",
                r.R / r.S,
                ",",
                r.stage,
            )
        end
    end
end
