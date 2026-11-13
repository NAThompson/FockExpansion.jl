# Matching of the inner Fock family to the close-coupling outer family, in the harness of
# ../matching (same shells, nodes, weights, value and ρ-derivative rows, E interpolation).
#
# Outer unknowns: amplitudes of the first Nc columns of shell_cc.jl. Column 1 has amplitude
# 1 (it plays the role of the old outer series), columns 2..Nc enter through the `closed`
# mechanism of ../matching/match.jl.
include(joinpath(@__DIR__, "..", "matching", "match.jl"))
include("shell_cc.jl")
BLAS.set_num_threads(1)     # the scripts thread over cases

function load_cc(sh, tag, L, N, η, ρmax)
    cc = deserialize(ccfile(tag, L, N, η, ρmax))
    m2 = length(sh.α)
    full(M, ρ) =
        (F = zeros(Double64, m2, size(M, 2)); F[cc.rows, :] = ρ^-2.5 .* (cc.Bn * M); F)
    Dict(k => (full(v[1], cc.ρs[k[2]]), full(v[2], cc.ρs[k[2]])) for (k, v) in cc.out), cc
end
# first column as `ou`, columns 2..Nc as `closed`
function split_cc(ccd, Nc)
    ou = Dict(k => (v[1][:, 1:1], v[2][:, 1:1]) for (k, v) in ccd)
    cl = Nc > 1 ? Dict(k => (v[1][:, 2:Nc], v[2][:, 2:Nc]) for (k, v) in ccd) : nothing
    ou, cl
end

# least squares by QR with unit columns
function lsq_qr(A, b)
    cn = [norm(view(A, :, j)) for j in axes(A, 2)]
    c = (qr(A ./ cn') \ b) ./ cn
    (; c, res = norm(A * c - b) / norm(b))
end
res2(p::Problem, E) = Float64(lsq_qr(at(p, E)...).res)^2

# argmin of R(E)²: scan, then repeated parabola through three points.
function solve_qr(p::Problem; nscan = 9)
    lo, hi = extrema(p.Es)
    xs = range(lo, hi; length = nscan)
    fs = [res2(p, x) for x in xs]
    i = argmin(fs)
    edge = i == 1 || i == nscan
    E = xs[i]
    δ = step(xs)
    for it = 1:6
        f0, fm, fp = res2(p, E), res2(p, E - δ), res2(p, E + δ)
        den = fm - 2 * f0 + fp
        den > 0 || break
        E += clamp(δ * (fm - fp) / (2den), -δ, δ)
        E = clamp(E, lo, hi)
        δ = max(δ / 6, 2e-7)
    end
    f = lsq_qr(at(p, E)...)
    (; E, edge, res = Float64(f.res), a21 = Float64(f.c[2] / f.c[1]), c = f.c)
end

# misfit of the outer family alone to exact (Hylleraas) Cauchy data on the half shell
function misfit(sh, ccd, hy, r, iE, Nc; wpow = 0.5)
    rows = [i for i in eachindex(sh.α) if sh.α[i] <= π / 2]
    w = Float64.(sh.W[rows]) .^ wpow
    V, D = ccd[(iE, r)]
    A = Float64.(vcat(w .* V[rows, 1:Nc], w .* D[rows, 1:Nc]))
    b = vcat(w .* vec(hy[r][1])[rows], w .* vec(hy[r][2])[rows])
    c = qr(A) \ b
    e = A * c - b
    nr = length(rows)
    (;
        all = norm(e) / norm(b),
        val = norm(e[1:nr]) / norm(b[1:nr]),
        der = norm(e[(nr+1):end]) / norm(b[(nr+1):end]),
        c,
    )
end

if abspath(PROGRAM_FILE) == @__FILE__()
    tag = ARGS[1]
    L, N = parse.(Int, ARGS[2:3])
    η, ρmax = parse.(Float64, ARGS[4:5])
    Ncs = parse.(Int, split(ARGS[6], ","))
    rs = length(ARGS) > 6 ? parse.(Int, split(ARGS[7], ",")) : [1, 2, 3]
    sh = loadshell(tag)
    hy = deserialize(joinpath(cachedir(), tag * "_hyl.jls"))
    ccd, cc = load_cc(sh, tag, L, N, η, ρmax)
    nE = length(sh.Es)
    nodes = 1:(nE-1)
    Kmax = maximum(sh.Ks)
    E0 = Float64(Eref)
    @printf(
        "tag %s  L=%d N=%d η=%g ρmax=%g  (inner: k ≤ %d, K = %d)\n",
        tag,
        L,
        N,
        η,
        ρmax,
        sh.kfree,
        Kmax
    )
    println(
        "ρ0   Nc  U_Nc(ρ0)   misfit(all/val/der)             E*-Eref     R(E*)    a21-ref",
    )
    lk = ReentrantLock()
    for r in rs
        res = Vector{Any}(undef, length(Ncs))
        Threads.@threads :dynamic for j in eachindex(Ncs)
            Nc = min(Ncs[j], size(ccd[(1, r)][1], 2))
            mf = misfit(sh, ccd, hy, r, nE, Nc)
            ou, cl = split_cc(ccd, Nc)
            s = solve_qr(Problem(sh, ou, r, Kmax, 0; nodes, closed = cl))
            res[j] = (Nc, mf, s)
        end
        for (Nc, mf, s) in res
            @printf(
                "%.1f %4d %9.3f   %.2e %.2e %.2e   %+.3e%s  %.2e  %+.1e\n",
                Float64(sh.ρs[r]),
                Nc,
                cc.us[r][Nc],
                mf.all,
                mf.val,
                mf.der,
                s.E - E0,
                s.edge ? "*" : " ",
                s.res,
                s.a21 - a21ref
            )
        end
        flush(stdout)
    end
end
