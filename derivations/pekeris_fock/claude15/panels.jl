# Panel definitions for psi30's elliptic part, split by panel and by power of Z (R = 1).
#   x = (x1, x2) = (cos a, sin a cos th) in the unit disk;  r1^2 = (1+x1)/2, r2^2 = (1-x1)/2, xi^2 = 1-x2.
#   panel :ap, :am  (F_a, b = +x1, -x1, y = -xi/sqrt2);   :r1, :r2  (F_r, b = -x2, y = -r1, -r2)
#   F^(j) = c0^(j)(x) N0(b,y) + c2^(j)(x) N2(b,y),  N_k = int_0^1 t^k L(t) Ahat/sqrt(P) dt
using FockExpansion
const FE = FockExpansion
const PANELS = (:ap, :am, :r1, :r2)
const SQ2 = sqrt(2.0)
# (b, y^2) of a panel as functions of x
function by2(p::Symbol, x1, x2)
    p === :ap ? (x1, (1 - x2) / 2) : p === :am ? (-x1, (1 - x2) / 2) : p === :r1 ? (-x2, (1 + x1) / 2) : (-x2, (1 - x1) / 2)
end
# coefficient polynomials (c0, c2) of the Z^j part, j = 1, 2, in terms of (b, y2 = y^2)
function cpoly(p::Symbol, j::Int, b, y2)
    s2 = sqrt(oftype(float(b), 2))
    if p === :ap || p === :am
        j == 1 ? (-s2 * (1 - b^2) / 72, s2 * (b - 1) * (16 - 18b - 32y2) / 288) :
                 (s2 * (2 - b^2) / 64, 5 * s2 * (b - 1) * (2y2 - 1) / 32)
    else
        j == 1 ? (zero(b * y2), zero(b * y2)) : ((1 - b^2) / 18, 2 * (b - 1) * (2y2 - 1) / 9)
    end
end
# Q_t(x) = c0 + c2 t^2 as a function of x for panel p, charge power j
Qt(p, j, t, x1, x2) = (c = cpoly(p, j, by2(p, x1, x2)...); c[1] + c[2] * t^2)
# Coulomb factors: centre 0 = e2 (V0 = 1/xi), 1 = -e1 (1/r1), 2 = +e1 (1/r2)
coulomb(c::Int, x1, x2) = c == 0 ? 1 / sqrt(1 - x2) : c == 1 ? sqrt(2 / (1 + x1)) : sqrt(2 / (1 - x1))
# moments (N0, N2) of a panel at (a, beta): x1 = cos a, x2 = cos beta  (Float64: repo fixed rule; else adaptive)
function moments(p::Symbol, a, β; rtol = 1e-14)
    r1, r2 = cos(a / 2), sin(a / 2)
    sb, cb = sin(β / 2), cos(β / 2)
    if p === :ap
        b, y, opb, omb = cos(a), -sb, 2r1^2, 2r2^2
    elseif p === :am
        b, y, opb, omb = -cos(a), -sb, 2r2^2, 2r1^2
    else
        b, y, opb, omb = -cos(β), (p === :r1 ? -r1 : -r2), 2sb^2, 2cb^2
    end
    first(FE.panel(b, y, one(b), zero(b); rtol, opb, omb)), first(FE.panel(b, y, zero(b), one(b); rtol, opb, omb))
end
# panel part F_p^(j) at (a, beta)
function panelpart(p, j, a, β; rtol = 1e-14)
    N0, N2 = moments(p, a, β; rtol)
    c0, c2 = cpoly(p, j, by2(p, cos(a), cos(β))...)
    c0 * N0 + c2 * N2
end
