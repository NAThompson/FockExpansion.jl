# The N0 moment of every panel solves a Poisson equation with an elementary two-angle source (homogeneous degree -1):
#   Delta_6 int_0^1 dt L(t) C(r_i + t^2 r_j, t r12) = -(4/pi) atan(r_j/r_i)/(r_i r_j r12)
# (momentum space: the 6-D Fourier transform of C(r_i + t^2 r_j, t r12) is 32 pi^2 t/(|k_i+k_j| (t^2 k_i^2 + k_j^2)^2), and
#  int_0^1 t L(t) dt/(t^2 a + b)^2 = atan(sqrt(a/b))/((a+b) sqrt(ab)) = (a+b)^(-1) int_0^1 d eta/(b + eta^2 a)).
# On S^3 (R = 1), with Lambda^2 + 3 = -4 x (conformal Laplacian):
#   (Lambda^2+3) N0(+-cos a, -xi/sqrt2) = (2 sqrt2/pi) {a, pi - a}/(xi sin a),
#   (Lambda^2+3) N0(-v, -r_j)          = (2/pi) (pi - b)/(r_j sin b),      b = acos v.
# Check: spectral solve of (Lambda^2+3) n = h on the (X, Y) rectangle against the panel quadrature N0.
include("ref_spectral.jl")
for n in (24, 32, 40)
    R = Ref(n); g = R.g; a, b = g.α, g.β
    o = SOps(g, -3)
    wh = Dict(:ap => (8 / π) .* a .* cos.(b ./ 2), :am => (8 / π) .* (π .- a) .* cos.(b ./ 2),
        :r1 => (8 / π) .* (π .- b) .* sin.(a ./ 2), :r2 => (8 / π) .* (π .- b) .* cos.(a ./ 2))      # w h, w = 2 sin a sin b
    for p in PANELS
        sol = ssolve(g, o, wh[p], Matrix{Float64}[])
        @printf("n=%d %s: max |L_{-1}[h] - N0| on the grid = %.1e   (max |N0| = %.2f)\n", n, p, maximum(abs, sol .- R.mom[p][1]), maximum(abs, R.mom[p][1]))
    end
end
