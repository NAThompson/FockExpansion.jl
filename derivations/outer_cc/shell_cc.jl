# Outer close-coupling functions on the shells of a matching data set.
# For every shell ρ0 and E node: the adiabatic channel functions at ρ0 (eigenvectors X of
# U(ρ0), ordered by eigenvalue) serve as Dirichlet data; column μ is the decaying solution
# with value Φ_μ on the shell, and its ρ-derivative there is [(Y(ρ0, E) - 5/(2ρ0)) X]_μ.
# Stored: X and (Y - 5/(2ρ0)) X for the first `ncol` columns (channel space), and the
# rows of the surface functions at the nodes with α ≤ π/2.
# usage: julia -t 6 --project=../matching shell_cc.jl tag L N η ρmax [ncol]
using Serialization, DoubleFloats, LinearAlgebra, Printf
include("hscc.jl")
using .HSCC
cachedir() = get(ENV, "FOCK_MATCHING_CACHE", joinpath(tempdir(), "fock_matching"))
ccfile(tag, L, N, η, ρmax) =
    joinpath(cachedir(), @sprintf("%s_cc_L%d_N%d_h%g_R%g.jls", tag, L, N, η, ρmax))

function shell_cc(tag, L, N, η, ρmax; ncol = 400)
    sh = deserialize(joinpath(cachedir(), tag * ".jls"))
    ρs = Float64.(sh.ρs)
    Es = Float64.(sh.Es)
    s = HSCC.System(L, N)
    n = size(s)
    ncol = min(ncol, n)
    g = HSCC.grid(vcat(ρs, ρmax), η)
    keep = [findfirst(==(ρ), g) for ρ in ρs]
    t = @elapsed Y, _ = HSCC.sweep(s, Es, g; keep)
    rows = [i for i in eachindex(sh.α) if sh.α[i] <= π / 2]
    φ = Float64.(sh.α[rows]) ./ 2
    x = clamp.(cos.(Float64.(sh.β[rows])) ./ sin.(Float64.(sh.α[rows])), -1, 1)
    Bn = reduce(vcat, [HSCC.surface_row(s, φ[i], x[i])' for i in eachindex(rows)])
    out = Dict{Tuple{Int,Int},Any}()
    us = Dict{Int,Vector{Float64}}()
    Yref = Dict{Int,Matrix{Float64}}()      # Y - 5/(2ρ0) at the last energy (E_ref), complete
    for (r, ρ) in enumerate(ρs)
        e = HSCC.adiabatic(s, ρ)
        X = e.vectors[:, 1:ncol]
        us[r] = e.values
        Yref[r] = Y[(keep[r], length(Es))] - 2.5 / ρ * I
        for iE in eachindex(Es)
            out[(iE, r)] = (X, (Y[(keep[r], iE)] - 2.5 / ρ * I) * X)
        end
    end
    serialize(
        ccfile(tag, L, N, η, ρmax),
        (; L, N, η, ρmax, rows, Bn, out, us, Yref, ρs, Es),
    )
    @printf(
        "L=%d N=%d n=%d η=%g ρmax=%g: %d steps, %.0f s\n",
        L,
        N,
        n,
        η,
        ρmax,
        length(g) - 1,
        t
    )
end

if abspath(PROGRAM_FILE) == @__FILE__()
    BLAS.set_num_threads(4)
    a = ARGS
    shell_cc(
        a[1],
        parse(Int, a[2]),
        parse(Int, a[3]),
        parse(Float64, a[4]),
        parse(Float64, a[5]);
        ncol = length(a) > 5 ? parse(Int, a[6]) : 400,
    )
end
