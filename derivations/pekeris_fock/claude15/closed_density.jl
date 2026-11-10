# Closed forms of the fibre integrals (the areal densities rho_0, rho_2 of density.jl) in the two rational cases.
#   V  (a' = +nhat):  rho_k = m^(3/2)/(2 mu^2) J_k,   J_k = int_{t0}^1 L(t) t^k dt / ((1+m t^2) sqrt(g t^2 - (1-m))),
#        m = mu/(1-nu), g = 2/(1-nu) - 1 - m, t0^2 = (1-m)/g
#   O  (a' = -nhat):  rho_k = m^2 (1+nu)/(2 mu^(5/2)) I_k,  I_k = int_0^{t1} L(t) t^(k+1) dt / ((m+t^2) sqrt(A - B t^2)),
#        m = mu/(1+nu), A = 1-mu-nu, B = 1-mu+nu, t1 = min(1, sqrt(A/B))
# With t = t0 cosh(phi), Y = e^phi (for O after t -> 1/t, which turns I_0 into the V-type integral over (max(1,t0), inf)):
#   dt/sqrt(g t^2-(1-m)) = dY/(Y sqrt g),  1/(1 + m t^2) dY/Y = [Y/(Y^2+e2^2) - Y/(Y^2+e1^2)] dY / sqrt(1+b^2),
#   b^2 = m t0^2, e1 = (1+sqrt(1+b^2))/b, e2 = 1/e1,   L = log |(Y+a1)(Y+a2)/((Y-a1)(Y-a2))|, a1,2 = e^(-+phi1), cosh(phi1) = 1/t0,
# and  int log|Y-c| dY/(Y-z) = log|Y-c| log((Y-z)/(c-z)) + Li2((Y-c)/(z-c)).
# Result: dilogarithms, except on the sub-triangle nu > 0 of case O (fibre does not reach t = 1), where a1,2 = e^(-+i theta)
# and the integral is complete: I_0 = pi [pi/2 - atan(sqrt((T0-1)/(1+m T0))) - atan(sqrt m)]/sqrt(A + m B), T0 = B/A (elementary).
include("density.jl")
const BERN = (1.0, -1 / 2, 1 / 6, 0.0, -1 / 30, 0.0, 1 / 42, 0.0, -1 / 30, 0.0, 5 / 66, 0.0, -691 / 2730, 0.0, 7 / 6, 0.0, -3617 / 510, 0.0,
    43867 / 798, 0.0, -174611 / 330, 0.0, 854513 / 138, 0.0, -236364091 / 2730, 0.0, 8553103 / 6)
function li2(z::ComplexF64)
    z == 0 && return z
    abs(z) > 1 && return -li2(1 / z) - π^2 / 6 - log(-z)^2 / 2
    if real(z) > 0.5
        z == 1 && return complex(π^2 / 6)
        return -li2(1 - z) + π^2 / 6 - log(z) * log(1 - z)
    end
    u = -log(1 - z); s = zero(z); p = u; f = 1.0
    for n = 0:length(BERN)-1
        f *= (n + 1)                     # (n+1)!
        s += BERN[n+1] * p / f; p *= u
    end
    s
end
li2(x::Real) = real(li2(complex(float(x))))
chi2(x) = (li2(x) - li2(-x)) / 2
Pprim(Y, c, z) = Y == c ? zero(z) : log(abs(Y - c)) * log((Y - z) / (c - z)) + li2((Y - c) / (z - c))
Gprim(Y, η, a1, a2) = (z = complex(0.0, η); real(Pprim(Y, -a1, z) + Pprim(Y, -a2, z) - Pprim(Y, a1, z) - Pprim(Y, a2, z)))
Ginf(η, a1, a2) = (λ(c) = log(complex(c, -η)); real(-(λ(-a1)^2 + λ(-a2)^2 - λ(a1)^2 - λ(a2)^2) / 2))
# V: (J_0, J_2) for slope m and g
function Jclosed(m, omm, g)
    T0 = omm / g; r = sqrt(1 - T0); t0 = sqrt(T0)
    a1 = t0 / (1 + r); a2 = (1 + r) / t0                      # e^(-+phi1); eps = a1^2
    b2 = m * T0; e1 = (1 + sqrt(1 + b2)) / sqrt(b2); e2 = 1 / e1
    Jinf = (π^2 / 4 - 2chi2(a1^2)) / sqrt(g)
    J0 = ((Gprim(a2, e2, a1, a2) - Gprim(1.0, e2, a1, a2)) - (Gprim(a2, e1, a1, a2) - Gprim(1.0, e1, a1, a2))) / sqrt(g * (1 + b2))
    J0, (Jinf - J0) / m
end
# O: (I_0, I_2) for m, A, B
function Iclosed(m, A, B)
    T0 = B / A; b2 = m * T0
    if T0 >= 1                                                   # nu >= 0: complete integral, elementary
        I0 = π * (π / 2 - atan(sqrt((T0 - 1) / (1 + b2))) - atan(sqrt(m))) / sqrt(A + m * B)
        Iinf = π / sqrt(B) * (1 - sqrt(max(0.0, 1 - A / B)))
    else
        r = sqrt(1 - T0); t0 = sqrt(T0); a1 = t0 / (1 + r); a2 = (1 + r) / t0
        e1 = (1 + sqrt(1 + b2)) / sqrt(b2); e2 = 1 / e1
        I0 = ((Ginf(e2, a1, a2) - Gprim(a2, e2, a1, a2)) - (Ginf(e1, a1, a2) - Gprim(a2, e1, a1, a2))) / sqrt(A + m * B)
        Iinf = (2sqrt(B) * asin(sqrt(T0)) + sqrt(A - B) * log((A - B) / A)) / B
    end
    I0, Iinf - m * I0
end
function rho_closed(dom, s1, s1c, s2, s2c)
    if dom === :Vfan
        μ = s1 * s2
        return s1^1.5 / (2μ^2) .* Jclosed(s1, s1c, 2 / s2 - 1 - s1)
    elseif dom === :Ofan
        μ = s1 * s2
        return s1^2 * s2 / (2μ^2.5) .* Iclosed(s1, 2s2c + s2 * s1c, s2 * s1c)
    elseif dom === :Otop
        μ = s2; ν = s2c * s1; m = μ / (1 + ν)
        return m^2 * (1 + ν) / (2μ^2.5) .* Iclosed(m, s2c * s1c, s2c * (1 + s1))
    end
    rho_num(dom, s1, s1c, s2, s2c)
end
# closed form in the interior, quadrature of the fibre near the edges (where the dilogarithms cancel)
function rho_hybrid(dom, s1, s1c, s2, s2c; edge = 1e-3)
    (dom in (:Vfan, :Ofan, :Otop) && min(s1, s1c, s2, s2c) > edge) ? rho_closed(dom, s1, s1c, s2, s2c) : rho_num(dom, s1, s1c, s2, s2c)
end
if abspath(PROGRAM_FILE) == @__FILE__
    println("closed form vs tanh-sinh of the fibre integral (relative differences of rho_0, rho_2):")
    for dom in (:Vfan, :Ofan, :Otop), (s1, s2) in ((0.3, 0.4), (0.8, 0.15), (0.05, 0.9), (0.6, 0.6), (0.97, 0.5))
        a = rho_closed(dom, s1, 1 - s1, s2, 1 - s2); b = rho_num(dom, s1, 1 - s1, s2, 1 - s2)
        @printf("%s (%.2f, %.2f): rho = %.12g %.12g   rel. diff %.1e %.1e\n", dom, s1, s2, a..., a[1] / b[1] - 1, a[2] / b[2] - 1)
    end
    include("ref_spectral.jl")
    R = Ref(32)
    for pt in ((0.7, 1.1), (2.2, 0.6)), (c, p) in ((1, :ap), (2, :ap), (0, :r1), (0, :r2))
        ref = [interp(R.g, piece(R, c, p, j), pt...) for j = 1:2]
        t = @elapsed v = piece_density(c, p, xvec(pt...); h = 1 / 12, rho = rho_hybrid)
        @printf("(%.1f,%.1f) c=%d %s [%s] closed density: j=1 % .13f (%.1e)  j=2 % .13f (%.1e)   %.2f s\n", pt..., c, p, case_of(c, p), v[1], v[1] - ref[1], v[2], v[2] - ref[2], t)
    end
end
