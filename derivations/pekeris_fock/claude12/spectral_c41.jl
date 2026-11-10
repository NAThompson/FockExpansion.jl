# High-precision Y4l coefficients of psi41 (pure-Z sectors, E = a21 = 0) from the spectral chain.
# Only k <= 3 solves are needed: c_l = -P_l[2 psi42 - 2 V psi30]/12, psi42 = P[2 V psi31]/24 (P = Y4 projection).
# usage: julia spectral_c41.jl n bits
include(joinpath(@__DIR__, "..", "..", "k4", "fock_spectral_cheb.jl"))
n = parse(Int, ARGS[1]); bits = parse(Int, ARGS[2])
setprecision(BigFloat, bits)
T = BigFloat
g = SGrid(T, n)
t0 = time()
ops = Dict(k => SOps(g, k * (k + 4)) for k = 1:3)
println("ops done ", time() - t0); flush(stdout)
hbs = Dict(k => HBasis(g, k) for k = 1:4)
wv0 = 2sqrt(T(2)) * sin.(g.α) .* cos.(g.β ./ 2); wv1 = 4 * sin.(g.β) .* (cos.(g.α ./ 2) + sin.(g.α ./ 2))
# returns dictionary of pieces for charge Z:  harmonic coefs (Y40,Y41,Y42) of V0*psi30, V1*psi30, psi42
function run(Z)
    wV = wv0 - Z * wv1
    ψ = Dict{Tuple{Int,Int},Matrix{T}}((0, 0) => ones(T, n, n))
    get0(k, p) = get(ψ, (k, p), zeros(T, n, n))
    for k = 1:3
        o = ops[k]; hb = hbs[k]
        for p = (k÷2):-1:0
            wh(ψk1) = g.w .* (2(k + 2) * (p + 1) * ψk1 + (p + 1) * (p + 2) * get0(k, p + 2)) - 2wV .* get0(k - 1, p)
            if iseven(k) && p < k ÷ 2 && haskey(ψ, (k, p + 1))
                cc = -hcoef(hb, wh(get0(k, p + 1)), 1 ./ g.w) ./ (2(k + 2) * (p + 1))
                ψ[(k, p+1)] += hcombo(hb, cc)
            end
            ψ[(k, p)] = ssolve(g, o, wh(get0(k, p + 1)), hb)
        end
    end
    hb = hbs[4]
    P(wf) = hcoef(hb, wf, 1 ./ g.w)
    c42 = P(2wV .* ψ[(3, 1)]) / 24
    a = P(wv0 .* ψ[(3, 0)]); b = P(wv1 .* ψ[(3, 0)])
    (c42 = c42, v0 = a, v1 = b, c41 = -(2c42 - 2a + 2Z * b) / 12)
end
Zs = 0:4
R = [run(T(z)) for z in Zs]
println("chain done ", time() - t0)
A = [T(z)^m for z in Zs, m in 0:4]
for key in (:c41, :v0, :v1, :c42), l in (1, 3)
    co = A \ [getfield(r, key)[l] for r in R]
    for m = 0:4
        println(key, " l=", l == 1 ? 0 : 2, " Z^", m, " ", co[m+1])
    end
end
