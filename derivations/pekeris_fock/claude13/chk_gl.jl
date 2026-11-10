# Independent purity check (tensor Gauss-Legendre in X = alpha - beta, Y = alpha + beta; measure sin(alpha) sin(beta) dX dY):
# Y4 components of the repo's psi41_z2 (BigFloat) and of F1 with the constants of y4const.txt.
include("closed13.jl"); load_y4c()
setprecision(BigFloat, 384)
function gl(n)
    x = [cos(big(π) * (i - big(1) / 4) / (n + big(1) / 2)) for i = 1:n]; w = similar(x)
    for i = 1:n
        local dp
        for _ = 1:12
            p0, p1 = one(x[i]), x[i]
            for k = 2:n
                p0, p1 = p1, ((2k - 1) * x[i] * p1 - (k - 1) * p0) / k
            end
            dp = n * (x[i] * p1 - p0) / (x[i]^2 - 1)
            x[i] -= p1 / dp
        end
        w[i] = 2 / ((1 - x[i]^2) * dp^2)
    end
    x, w
end
for n in (50, 70)
    x, w = gl(n); pi2 = big(π) / 2
    acc = zeros(BigFloat, 6)
    for i = 1:n, j = 1:n
        X, Y = pi2 * x[i], big(π) + pi2 * x[j]
        a, b = (X + Y) / 2, (Y - X) / 2
        t = acos(cos(b) / sin(a)); m = w[i] * w[j] * sin(a) * sin(b)
        p = parts13(a, t)
        f = FE.psi41_z2(a, t); f1 = F13(1, p)
        acc .+= m .* [f * p.Y40, f * p.Y42, p.Y40^2, p.Y42^2, f1 * p.Y40, f1 * p.Y42]
    end
    println("GL n=$n: psi41_z2 Y4 components ", Float64(acc[1] / acc[3]), " ", Float64(acc[2] / acc[4]), "   F1: ", Float64(acc[5] / acc[3]), " ", Float64(acc[6] / acc[4]))
end
