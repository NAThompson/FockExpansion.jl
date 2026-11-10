# Plain Fock chain in Double64: the base solution (ψ00 = 1, free constants 0) and the response
# to every exchange-symmetric free constant a_kl (k ≤ K), sampled at fixed angles. Every dressed
# series is a pointwise Cauchy product of these (validate.jl), so this is the only chain run
# the experiments need.
# With an arm label (see ARMS in common.jl) the dressed chain is run instead, with dressed free
# constants b_kl for k ≤ kc only: the constants of higher order are zero in the dressed sense.
# usage: julia -t 8 --project=. responses.jl n K out.jls [arm] [kc]
include("common.jl")
include("dressed.jl")
n = parse(Int, ARGS[1])
K = parse(Int, ARGS[2])
arm = get(ARGS, 4, "plain")
kc = parse(Int, get(ARGS, 5, ARGS[2]))
const Eex = T(big"-2.903724377034119598311159245194404446696905")
g = SGrid(T, n)
# angles: the 10×10 set of ../radius/fit.jl, then a 20×20 tensor set in the chart coordinates
angs = [(T(π) * (i - T(1) / 2) / 10, T(π) * (j - T(1) / 2) / 10) for i = 1:10 for j = 1:10]
m = 20
for i = 1:m, j = 1:m
    tx = -1 + T(2i - 1) / m
    ty = -1 + T(2j - 1) / m
    α = T(π) / 2 + T(π) / 4 * (tx + ty)
    β = T(π) / 2 + T(π) / 4 * (ty - tx)
    push!(angs, (α, acos(clamp(cos(β) / sin(α), -1, 1))))
end
# barycentric interpolation rows, as in `interp`
function rows(α, θ)
    P = T(π)
    β = acos(sin(α) * cos(θ))
    tx, ty = 2(α - β) / P, 2(α + β - P) / P
    x = [cos(P * (j + T(1) / 2) / n) for j = 0:n-1]
    bw = [(-1)^j * sin(P * (j + T(1) / 2) / n) for j = 0:n-1]
    ax = bw ./ (tx .- x)
    ay = bw ./ (ty .- x)
    ax / sum(ax), ay / sum(ay)
end
R = [rows(a, t) for (a, t) in angs]
sample(ψ) = Dict(kp => [ax' * F * ay for (ax, ay) in R] for (kp, F) in ψ)
cache = Dict{Int,Any}()
sfun = only(f for (name, f) in ARMS if name == arm)
s = [sfun(g.α[i], acos(clamp(cos(g.β[i]) / sin(g.α[i]), -1, 1))) for i in CartesianIndices(g.α)]
t = @elapsed base = sample(dfock(g; Z = 2, E = Eex, kmax = K, s, cache))
@printf("base run: %.1f s\n", t)
frees = [(k, l) for k = 2:2:kc for l = 0:k÷2 if iseven(k ÷ 2 - l)]
resp = Vector{Any}(undef, length(frees))
t = @elapsed Threads.@threads for j in eachindex(frees)
    resp[j] = sample(dfock(g; Z = 2, E = Eex, kmax = K, s, free = Dict(frees[j] => 1), psi00 = 0, cache))
end
@printf("%d responses: %.1f s\n", length(frees), t)
serialize(ARGS[3], (; n, K, arm, angs, frees, base, resp))
