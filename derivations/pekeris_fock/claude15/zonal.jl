# Elementary zonal solutions (derivations/k4/feynman41.jl): pure L4+[x^mu/(1 - q.x)] for the six monomials
# mu = 1, x1, x2, x1^2, x1 x2, x2^2, q = (q1, q2, 0, 0) inside the unit ball, om = 1 - |q|^2 supplied accurately.
include("../../k4/feynman41.jl")
# Small |q|: f = sum_n f_n z^n, z = q.x; z^n = sum_m A_nm rho^(n-m) H_m with H_m = rho^m U_m(c) a polynomial in (z, rho^2)
# (H_{m+1} = 2 z H_m - rho^2 H_{m-1}); L4+ divides the degree-m zonal harmonic by 4m(m+2) - 32 and drops m = 2.
# Written in (z, rho^2) only, so it is analytic at q = 0 (the (rho, c) form of feynman41.jl loses derivatives there).
const NSER = 60
const SER_TAB = let
    A = zeros(NSER + 1, NSER + 2); A[1, 1] = 1
    for n = 0:NSER-1, m = 0:n
        A[n+1, m+1] == 0 && continue
        A[n+2, m+2] += A[n+1, m+1] / 2
        m > 0 && (A[n+2, m] += A[n+1, m+1] / 2)
    end
    fn(kind, n) = kind === :inv ? 1.0 : kind === :log ? (n == 0 ? 0.0 : -1 / n) : (n == 0 ? 0.0 : n == 1 ? -1.0 : 1 / (n * (n - 1)))
    Dict(kind => [[m == 2 ? 0.0 : fn(kind, m + 2k) * A[m+2k+1, m+1] / (4m * (m + 2) - 32) for k = 0:(NSER-m)÷2] for m = 0:NSER] for kind in (:inv, :log, :xlog))
end
function zonal_series2(kind, z, ρ2)
    B = SER_TAB[kind]
    s = zero(z * ρ2); Hm1 = zero(s); H = one(s)
    for m = 0:NSER
        s += H * evalpoly(ρ2, B[m+1])
        Hm1, H = H, 2z * H - ρ2 * Hm1
    end
    s
end
const RHO2_SERIES = 0.2
# Large |q|: derivatives with respect to q are taken only along the rotation of q (tangential), where rho and om stay
# fixed; radial ones are removed algebraically with c/l = (1/l - 1)/rho.  With x_par = c = qhat.x, x_perp = qperp.x and
# u_k(c) the pure zonal profiles of 1/l, log l, l log l  (L4+[1] = -1/32, L4+[harmonic of degree 1] = -1/20):
#   L[c/l] = (u_inv + 1/32)/rho,   L[c^2/l] = (u_inv + 1/32 + rho c/20)/rho^2,   L[x_perp/l] = -(x_perp/rho) u_log',
#   L[c x_perp/l] = (x_perp/rho)(1/20 - u_log'/rho),
#   L[x_perp^2/l] = (x_perp^2 u_xlog'' - c u_xlog' - u_log + u_xlog + rho c/20)/rho^2.
# This is stable for om -> 0 (only the VALUE of the purity constant M(rho) is needed, never its om-derivatives).
# Degree-2 content of the variation-of-parameters solution for 1/l: with 1/(1 - rho c) = (1+z^2) sum_m z^m U_m(c),
# z = rho/(1+sqrt(om)), it is u_2 = -(1/12) sum_{m != 2} (m+1) f_m/((m-2)(m+4)); summed in closed form. Equal to
# (2/pi) Mzonal(:inv) (1e-15), but stable for om -> 0, where Mzonal cancels like eps/sqrt(om).
function u2inv(ρ, om)
    sω = sqrt(om); z = ρ / (1 + sω)
    lg = -log((sω - om / (1 + ρ)) / ρ)          # -log(1 - z)
    A = -1 / 2 - z + z^2 * lg
    B = (lg - z - z^2 / 2 - z^3 / 3) / z^4 - z^2 / 6
    -(1 + z^2) * (A + B) / 24
end
function zonal6_big(q1, q2, om, x)
    ρ = sqrt(q1^2 + q2^2); n1, n2 = q1 / ρ, q2 / ρ
    d2 = (x[1] - q1)^2 + (x[2] - q2)^2 + x[3]^2 + x[4]^2
    ℓ0 = (d2 + om) / 2
    sγ2 = (d2 - (om / (1 + ρ))^2) / (4ρ)
    γ0 = 2asin(sqrt(clamp(sγ2, 0.0, 1.0))); c0 = 1 - 2sγ2
    xp = -n2 * x[1] + n1 * x[2]
    prof(kind, δ) = (c = c0 + δ; zonal(kind, ρ, om, γ0 + (acos(c) - acos(c0)), ℓ0 - ρ * δ) - (2 / π) * Mzonal(kind, ρ, om) * (4c^2 - 1))
    ui = zonal(:inv, ρ, om, γ0, ℓ0) - u2inv(ρ, om) * (4c0^2 - 1)
    ul, dl = (d = prof(:log, ForwardDiff.Dual(0.0, 1.0)); (ForwardDiff.value(d), ForwardDiff.partials(d, 1)))
    d = prof(:xlog, ForwardDiff.Dual(ForwardDiff.Dual(0.0, 1.0), ForwardDiff.Dual(1.0, 0.0)))
    ux, dx, ddx = ForwardDiff.value(ForwardDiff.value(d)), ForwardDiff.partials(ForwardDiff.value(d), 1), ForwardDiff.partials(ForwardDiff.partials(d, 1), 1)
    Lc = (ui + 1 / 32) / ρ
    Lcc = (ui + 1 / 32 + ρ * c0 / 20) / ρ^2
    Lp = -(xp / ρ) * dl
    Lcp = (xp / ρ) * (1 / 20 - dl / ρ)
    Lpp = (xp^2 * ddx - c0 * dx - ul + ux + ρ * c0 / 20) / ρ^2
    (ui, n1 * Lc - n2 * Lp, n2 * Lc + n1 * Lp, n1^2 * Lcc - 2n1 * n2 * Lcp + n2^2 * Lpp,
        n1 * n2 * (Lcc - Lpp) + (n1^2 - n2^2) * Lcp, n2^2 * Lcc + 2n1 * n2 * Lcp + n1^2 * Lpp)
end
const RHO2_SERIES = 0.2
function zonal6_small(q1, q2, x)
    F(v, kind) = zonal_series2(kind, (q1 + v[1]) * x[1] + (q2 + v[2]) * x[2], (q1 + v[1])^2 + (q2 + v[2])^2)
    v0 = [0.0, 0.0]
    g = ForwardDiff.gradient(v -> F(v, :log), v0)
    H = ForwardDiff.hessian(v -> F(v, :xlog), v0)
    (F(v0, :inv), -g[1], -g[2], H[1, 1], H[1, 2], H[2, 2])
end
zonal6(q1, q2, om, x) = q1^2 + q2^2 < RHO2_SERIES ? zonal6_small(q1, q2, x) : zonal6_big(q1, q2, om, x)
function zonal6_old(q1, q2, om, x)
    F(v, kind) = Uf(kind, q1 + v[1], q2 + v[2], om - 2(q1 * v[1] + q2 * v[2]) - v[1]^2 - v[2]^2, x)
    v0 = [0.0, 0.0]
    g = ForwardDiff.gradient(v -> F(v, :log), v0)
    H = ForwardDiff.hessian(v -> F(v, :xlog), v0)
    (F(v0, :inv), -g[1], -g[2], H[1, 1], H[1, 2], H[2, 2])
end
# coefficients (a0, a1, a2, a11, a12, a22) of a quadratic f(x1, x2)
function quadcoef(f)
    f00, fp0, fm0, f0p, f0m, f11 = f(0.0, 0.0), f(1.0, 0.0), f(-1.0, 0.0), f(0.0, 1.0), f(0.0, -1.0), f(1.0, 1.0)
    a1, a11 = (fp0 - fm0) / 2, (fp0 + fm0) / 2 - f00
    a2, a22 = (f0p - f0m) / 2, (f0p + f0m) / 2 - f00
    (f00, a1, a2, a11, f11 - f00 - a1 - a2 - a11 - a22, a22)
end
dot6(a, z) = a[1] * z[1] + a[2] * z[2] + a[3] * z[3] + a[4] * z[4] + a[5] * z[5] + a[6] * z[6]
# tanh-sinh nodes/weights on (0,1): returns (x, 1-x, w) so that both endpoint distances are accurate
function de01(; h = 1 / 8, tmax = 3.2)
    xs = Float64[]; cs = Float64[]; ws = Float64[]
    for j = -round(Int, tmax / h):round(Int, tmax / h)
        τ = j * h; s = π / 2 * sinh(τ)
        x = 1 / (1 + exp(-2s)); c = 1 / (1 + exp(2s))
        w = h * π / 2 * cosh(τ) / (2cosh(s)^2)
        (x > 0 && c > 0 && w > 1e-300) || continue
        push!(xs, x); push!(cs, c); push!(ws, w)
    end
    xs, cs, ws
end
