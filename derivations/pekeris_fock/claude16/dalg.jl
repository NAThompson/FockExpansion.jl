# D_alg(alpha, beta, Z): word-weight-0 part of FockExpansion.classical in claude14's word basis (base point 0 in phi, eta, psi, chi).
# Same algebra as alg.py; generic number type.  x = xi, h0 = sqrt(1+v), s = sigma, d = r1 - r2.
function dalg_K(m, d, s, x, h, Z, π)
    for _ = 1:mod(m, 4)
        d, s = -s, d
    end
    Z * (d * (-9s^2 + 6s * x + 8x^2 - 8) - h * (5 - 2x^2)) / (144π) - Z^2 * 5 * (x^2 - 1) * (d + h) / (32π)
end
function dalg_N(m, d, s, x, h, π)
    ν = m in (0, 2) ? x^2 - s^2 : m == 1 ? 9s^2 + x^2 - 2 - 8s * h : 9s^2 + x^2 - 2 + 8s * h
    d * ν / (36π)
end
dalg_e(d, s, x, h, Z) = Z * (7s * d * h + 9s^3 + 8s * x^2 - 26s + 10x^3 - 12x) / 72 + Z^2 * s * (137d * h + 64s^2 - 154x^2 + 26) / 288
function D_alg(α::T, β::T, Z) where {T}
    π = T(Base.MathConstants.pi); G = T(Base.MathConstants.catalan); l2 = log(T(2))
    r1, r2 = cos(α / 2), sin(α / 2)
    s, d = r1 + r2, r1 - r2
    x, h0 = sqrt(T(2)) * sin(β / 2), sqrt(T(2)) * cos(β / 2)
    Lq = π * l2 / 8 + G / 2
    v = zero(T)
    for sign in (1, -1)
        h = sign * h0
        kk(m) = dalg_K(m, d, s, x, h, Z, π) + Z^2 * dalg_N(m, d, s, x, h, π)
        v += 4 * (kk(1) - kk(-1)) * Lq + dalg_e(d, s, x, h, Z) * l2
    end
    v += 2Z^2 / (9π) * (r2 * (8r2^2 + x^2 - 5) + r1 * (8r1^2 + x^2 - 5)) * Lq
    e0 = x * (3 - 2x^2) / 72
    e1 = -x * (5x^2 - 6) * (l2 + 4G / π) / 72 - π * x * (1 - x^2) / 36 + x * (91x^2 - 106) / (144π) + (4s^3 + 4s^2 * x - 32s * x^2 + 4s - 27x^3 + 26x) / 288
    e2 = -s * (1 - x^2) * (l2 + 4G / π) / 12 + 53s * (1 - x^2) / (72π) + π * (16s^3 - 4s * x^2 - 28s - 45x^3 + 45x) / 576 -
         (503s^3 - 375s^2 * x + 384s * x^2 - 1212s - 656x^3 + 960x) / 864
    e3 = -s * (5s^2 - 3) / 36
    v + e0 + Z * e1 + Z^2 * e2 + Z^3 * e3
end
"Z^1, Z^2 coefficients of a cubic from its values at Z = 0, 1, 2, 3"
zcoef(y0, y1, y2, y3) = ((-11 * y0 + 18 * y1 - 9 * y2 + 2 * y3) / 6, (2 * y0 - 5 * y1 + 4 * y2 - y3) / 2)   # (not 18f1: Float32 literal trap)
