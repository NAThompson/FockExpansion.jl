# Closed forms of L4+[V_c D_alg^(j)] (c = 0, 1; j = 1, 2): the word-weight-0 ("algebraic") sector of A1..A4, all constants
# {1, 1/pi, pi, log 2, G/pi} included, no fitted parameter.  Check vs 256-bit spectral L4+ (gen16.jl).
#   julia --project=../../.. closed_alg.jl g80.txt [g64.txt]
include("../claude13/psi40_sectors.jl")
"pure L4+[s], L4+[1/s] (claude14, ODE in alpha), L4+[v/s] = -s v/16 (vs.py), L4+[1] = -1/32, L4+[v] = -v/20"
function singles(p)
    (; π, α, s, c, v) = p
    c3, s3 = cos(3α), sin(3α)
    L4s = ((α - π / 2) * c3 / 45 - 17s3 / 450 + π * cos(2α) / 40 - π / 72) / (π * s)
    L4is = (-2 * (α - π / 2) * c3 + s3 - π) / (36π * s)
    (ONE = -one(π) / 32, V = -v / 20, S = L4s, IS = L4is, VS = -s * v / 16)
end
"(A1alg, A2alg, A3alg, A4alg) = L4+[V0 Dalg1], L4+[V1 Dalg1], L4+[V0 Dalg2], L4+[V1 Dalg2]"
function A_alg(α, θ)
    p = parts13(α, θ)
    (; π, G) = p
    l2 = log(2 * one(π))
    T = [F13(k, p) for k = 1:5]
    (; ONE, V, S, IS, VS) = singles(p)
    q(n, m) = one(π) * n / m
    a1 = ONE * (G / (18π) - l2 / 24 + q(1, 96) - 5 / (48π)) + S / 72 + T[1] * (17G / (18π) - 17l2 / 72 + q(1, 36)) +
         T[2] * (-G / (2π) + l2 / 8 + q(1, 72)) + T[5] * (-4G / (9π) + l2 / 9 - q(1, 9)) +
         V * (5G / (18π) - 5l2 / 24 - π / 36 + q(3, 32) - 91 / (144π))
    a2 = IS * (G / π - l2 / 4 - q(1, 6)) - 5ONE / 36 + S * (-G / π + l2 / 4 + q(1, 36)) +
         T[3] * (G / (3π) - l2 / 4 - π / 36 + q(5, 48) - 53 / (72π)) + T[4] * (-5G / (18π) + 5l2 / 24 + π / 36 - q(3, 32) + 91 / (144π)) +
         T[5] / 36 + (V + VS) * (8G / (9π) - 2l2 / 9 + q(2, 9))
    a3 = 71ONE / 864 + 125S / 288 + T[1] * (-5G / (4π) + 5l2 / 16 - π / 48 + q(709, 864) + 53 / (72π)) +
         T[2] * (-4G / (9π) + l2 / 3 + π / 36 - q(503, 864)) + T[5] * (61G / (36π) - 31l2 / 48 - π / 144 - q(4, 9) - 53 / (72π)) +
         V * (5π / 64 - q(41, 54))
    a4 = IS * (8G / (9π) - 2l2 / 3 - π / 18 + q(325, 432)) - 89ONE / 216 + S * (-8G / (9π) + 2l2 / 3 + π / 18 - q(503, 432)) +
         T[3] * (5π / 64 - q(65, 96)) + T[4] * (q(41, 54) - 5π / 64) + 125T[5] / 144 +
         (V + VS) * (-61G / (18π) + 31l2 / 24 + π / 72 + q(8, 9) + 53 / (36π))
    (a1, a2, a3, a4)
end
if abspath(PROGRAM_FILE) == @__FILE__
    setprecision(BigFloat, 256)
    ld(f) = [parse.(BigFloat, split(l)) for l in eachline(f) if !startswith(l, "#")]
    rows = ld(ARGS[1])
    err = zeros(BigFloat, 4)
    for r in rows
        a = A_alg(r[1], r[2])
        for i = 1:4
            err[i] = max(err[i], abs(a[i] - r[6+i]))
        end
    end
    println("points: ", length(rows), "   max |closed - spectral| for L4+[V0 Dalg1], [V1 Dalg1], [V0 Dalg2], [V1 Dalg2]:")
    println(Float64.(err))
    if length(ARGS) > 1
        r2 = ld(ARGS[2])
        println("spectral n-convergence (max over points) columns A1..A4, alg1..4: ", [Float64(maximum(abs(x[k] - y[k]) for (x, y) in zip(rows, r2))) for k = 3:10])
    end
end
