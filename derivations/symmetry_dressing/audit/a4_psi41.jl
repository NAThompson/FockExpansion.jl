# (c) psi41 of the repo against the ladder.  Run from the repo root: julia --project=. derivations/symmetry_dressing/audit/a4_psi41.jl
using FockExpansion, ForwardDiff
const F4 = FockExpansion
include("a4_rhs_Z2.jl")   # Z^2 part of  2 V psi31 - 2 E psi21 - 24 psi42/rho^2  with psi31 = Phi^1(R2 1), psi42 = R2 R2 1/2 (sympy, a3_ladder.py)
println("1. Z^2 part of psi41 (closed form psi41_z2): (Delta_S + 32) z2 = ladder source, ForwardDiff Hessian")
for (a, t) in ((0.7, 1.1), (1.5, 0.3), (2.3, 2.0), (0.2, 2.9), (2.9, 0.4))
    f = x -> F4.psi41_z2(x[1], x[2])
    g, H = ForwardDiff.gradient(f, [a, t]), ForwardDiff.hessian(f, [a, t])
    lapS = 4*(H[1, 1]+2cot(a)*g[1]+(H[2, 2]+cot(t)*g[2])/sin(a)^2)
    r1, r2 = cos(a/2), sin(a/2); r12 = sqrt(1-sin(a)*cos(t))
    println("   (α,θ) = ($a, $t): residual ", lapS+32f([a, t])-rhsZ2(r1, r2, r12))
end
# 2. harmonic part of psi41 = N4 1 + c2 R2(q1.q2) (+ gauge): k = 4 solvability of the LOG-FREE level,
#    <Y4l, 12 psi41 + 2 psi42 - 2 V psi30 + 2 E psi20> = 0, at parameters different from the repo's test.
function sphere_integral(f; n = 16, levels = 8)
    rule = F4.gauss(n)
    A = sort(unique(vcat(F4.graded_points(0.0, π/2, true, true; levels), F4.graded_points(π/2, Float64(π), true, true; levels))))
    T = F4.graded_points(0.0, Float64(π), true, false; levels)
    F4.rule_sum(a -> sin(a)^2*F4.rule_sum(t -> f(a, t)*sin(t), T, rule), A, rule)
end
ξ(a, t) = F4.xi_stable(a, t)
println("2. solvability at k = 4 (needs psi30 and psi20: the full recursion, not R2)")
for (Z, E, a21) in ((2.0, -2.9037, 0.17), (1.0, -0.5277, -0.4))
    for (nm, Y) in (("Y40", F4.harmonic40), ("Y42", F4.harmonic42))
        V(a, t) = 1/ξ(a, t)-Z*(1/sin(a/2)+1/cos(a/2))
        full(a, t) = Y(a, t)*(12psi41(a, t; Z, E, a21)+2psi42(a, t; Z)-2V(a, t)*psi30(a, t; Z, E, a21, rtol = 1e-12)+2E*psi20(a, t; Z, E, a21))
        noharm(a, t) = full(a, t)-12Y(a, t)*F4.psi41_harmonic(a, t; Z, E, a21)
        onlyR2(a, t) = noharm(a, t)+12Y(a, t)*(-Z*(5π-14)*a21/(90π))*(F4.harmonic40(a, t)+4F4.harmonic42(a, t))
        println("   Z=$Z E=$E a21=$a21 $nm: with repo constants ", sphere_integral(full),
                ";  control without harmonic part ", sphere_integral(noharm),
                ";  with only the R2 (a21) term ", sphere_integral(onlyR2))
    end
end
