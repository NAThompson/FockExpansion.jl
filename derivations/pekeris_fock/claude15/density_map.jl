# Dump the areal density rho_0(q') of three non-matching pieces on the Coulomb disk (for density_map.py).
include("closed_density.jl")
function rho_at(c, p, q1, q2)
    (a, nh) = geom(p); case = case_of(c, p)
    ν = q1 * nh[1] + q2 * nh[2]; μ = q1 * a[1] + q2 * a[2]
    if case === :V
        (0 < μ && ν > 0 && μ < 1 - ν) || return NaN
        s2 = 1 - ν; s1 = μ / s2; dom = :Vfan
    elseif case === :O
        (0 < μ < 1 - abs(ν)) || return NaN
        dom, s1, s2 = ν < 0 ? (:Ofan, μ / (1 + ν), 1 + ν) : (:Otop, ν / (1 - μ), μ)
    else
        (0 < ν < 1 - abs(μ)) || return NaN
        dom, s1, s2 = (μ > 0 ? :Atopp : :Atopm), ν / (1 - abs(μ)), abs(μ)
    end
    (0 < s1 < 1 && 0 < s2 < 1) || return NaN
    first(case === :A ? rho_num(dom, s1, 1 - s1, s2, 1 - s2) : rho_closed(dom, s1, 1 - s1, s2, 1 - s2))
end
n = 400
open(joinpath(@__DIR__, "density_map.csv"), "w") do io
    println(io, "q1,q2,V,O,A")
    for i = 1:n, k = 1:n÷2
        q1 = -1 + 2(i - 0.5) / n; q2 = (k - 0.5) / (n ÷ 2)
        println(io, q1, ",", q2, ",", rho_at(1, :ap, q1, q2), ",", rho_at(2, :ap, q1, q2), ",", rho_at(2, :r1, q1, q2))
    end
end
