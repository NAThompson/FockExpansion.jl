# Word form (four one-variable families) of the classical part D of psi30 (FockExpansion.classical), by powers of Z and by
# transcendental constants {1, 1/pi, pi, log 2, G/pi}:   D = e0 + sum_j Z^j sum_c c D_{j,c},  D_{j,c} = sum_tuples poly * I_tuple.
# In the separating coordinates:  w_- = phi (h = -h0),  w_+ = eta (h = +h0);  L(u) = I_0s(u),  T(u) = -I_0c(u),
#   L(u + pi/4) = L(pi/4) + I_0p + (pi/4) I_p,  L(u - pi/4) = -L(pi/4) + I_0m - (pi/4) I_m,  L(pi/4) = (pi/8) log 2 + G/2,
#   L(p/2) = -I_0s(chi),  L(alpha/2) = L(pi/4) + I_0p(psi) + (pi/4) I_p(psi),  L((pi-alpha)/2) = L(pi/4) - I_0m(psi) + (pi/4) I_m(psi),
#   log|2 cos w| = log 2 + I_c(w),  a = alpha - pi/2 = 2(phi + eta),  p = beta - pi = 2(eta - phi).
import sympy as sp

zh, wh = sp.symbols('zh wh')                      # exp(i phi), exp(i eta)
PI, L2, GC, Z, SQ = sp.symbols('PI L2 GC Z SQ')   # SQ = sqrt(2)
I = sp.I


def cs(a, b):  # cos(a phi + b eta), sin(a phi + b eta)
    e = zh**a * wh**b
    return (e + 1 / e) / 2, (e - 1 / e) / (2 * I)


sig = SQ * cs(1, 1)[0]; d = -SQ * cs(1, 1)[1]; x = SQ * cs(1, -1)[0]; h0 = SQ * cs(1, -1)[1]
r1 = (cs(1, 1)[0] - cs(1, 1)[1]) * SQ / 2; r2 = (cs(1, 1)[0] + cs(1, 1)[1]) * SQ / 2
s = sig


def K(m, d, s, x, h):
    for _ in range(m % 4):
        d, s = -s, d
    return Z * (d * (-9 * s**2 + 6 * s * x + 8 * x**2 - 8) - h * (5 - 2 * x**2)) / (144 * PI) - Z**2 * 5 * (x**2 - 1) * (d + h) / (32 * PI)


def Ncoef(m, d, s, x, h):
    nu = x**2 - s**2 if m in (0, 2) else (9 * s**2 + x**2 - 2 - 8 * s * h if m == 1 else 9 * s**2 + x**2 - 2 + 8 * s * h)
    return d * nu / (36 * PI)


def elam(d, s, x, h):
    return Z * (7 * s * d * h + 9 * s**3 + 8 * s * x**2 - 26 * s + 10 * x**3 - 12 * x) / 72 + Z**2 * s * (137 * d * h + 64 * s**2 - 154 * x**2 + 26) / 288


def classical_words():
    """{tuple: sympy coefficient}; tuple = (phi-word, eta-word, psi-word, chi-word)"""
    out = {}

    def add(t, c):
        out[t] = out.get(t, 0) + c
    Lq = PI * L2 / 8 + GC / 2
    for sign in (1, -1):
        h = sign * h0
        fam = 1 if sign == 1 else 0

        def tup(wd):
            t = ['', '', '', '']; t[fam] = wd
            return tuple(t)
        kk = lambda m: K(m, d, s, x, h) + Z**2 * Ncoef(m, d, s, x, h)
        add(tup(''), 4 * kk(-1) * (-Lq)); add(tup('0m'), 4 * kk(-1)); add(tup('m'), -PI * kk(-1))
        add(tup('0s'), 4 * kk(0))
        add(tup(''), 4 * kk(1) * Lq); add(tup('0p'), 4 * kk(1)); add(tup('p'), PI * kk(1))
        add(tup('0c'), 4 * kk(2))
        add(tup(''), elam(d, s, x, h) * L2); add(tup('c'), elam(d, s, x, h))
    c9 = -h0 * (Z * (2 * x**2 - 5) / (9 * PI) - 5 * Z**2 * (x**2 - 1) / (2 * PI))
    add(('', '', '', '0s'), -c9 / 2)
    A2 = 2 * Z**2 / (9 * PI) * r2 * (8 * r2**2 + x**2 - 5); A1 = 2 * Z**2 / (9 * PI) * r1 * (8 * r1**2 + x**2 - 5)
    add(('', '', '', ''), (A1 + A2) * Lq)
    add(('', '', '0p', ''), A2); add(('', '', 'p', ''), A2 * PI / 4)
    add(('', '', '0m', ''), -A1); add(('', '', 'm', ''), A1 * PI / 4)
    qa2 = Z * x * (2 * x**2 + 1) / (144 * PI) - 5 * Z**2 * x * (x**2 - 1) / (32 * PI)
    qa = 7 * Z * x * d * s / 144 + Z**2 * (x * d * s / 64 + d * (x**2 - 1) / (9 * PI))
    qp2 = Z**2 * s * (4 * s**2 + x**2 - 9) / (36 * PI)
    qp = -Z * h0 * (5 * x**2 - 4) / (36 * PI) + Z**2 * s * x * h0 / (18 * PI)
    # a = 2(phi+eta), p = 2(eta-phi);  phi^2 = 2 I_00(phi),  phi eta = I_0(phi) I_0(eta)
    add(('00', '', '', ''), 8 * (qa2 + qp2)); add(('', '00', '', ''), 8 * (qa2 + qp2)); add(('0', '0', '', ''), 8 * (qa2 - qp2))
    add(('0', '', '', ''), 2 * (qa - qp)); add(('', '0', '', ''), 2 * (qa + qp))
    e0 = x * (3 - 2 * x**2) / 72
    e1 = -x * (5 * x**2 - 6) * (L2 + 4 * GC / PI) / 72 - PI * x * (1 - x**2) / 36 + x * (91 * x**2 - 106) / (144 * PI) + (4 * s**3 + 4 * s**2 * x - 32 * s * x**2 + 4 * s - 27 * x**3 + 26 * x) / 288
    e2 = -s * (1 - x**2) * (L2 + 4 * GC / PI) / 12 + 53 * s * (1 - x**2) / (72 * PI) + PI * (16 * s**3 - 4 * s * x**2 - 28 * s - 45 * x**3 + 45 * x) / 576 - (503 * s**3 - 375 * s**2 * x + 384 * s * x**2 - 1212 * s - 656 * x**3 + 960 * x) / 864
    e3 = -s * (5 * s**2 - 3) / 36
    add(('', '', '', ''), e0 + Z * e1 + Z**2 * e2 + Z**3 * e3)
    return out


CONSTS = {'1': sp.Integer(1), '1/pi': 1 / PI, 'pi': PI, 'log2': L2, 'G/pi': GC / PI}


def to_poly(expr):
    """Laurent polynomial in zh^2, wh^2 (integer exponents of zeta, omega) -> {(a, b): complex}"""
    expr = sp.expand(expr)
    P = {}
    for term in sp.Add.make_args(expr):
        c, rest = term.as_independent(zh, wh)
        a = sp.degree(rest * zh**40, zh) - 40 if rest.has(zh) else 0
        b = sp.degree(rest * wh**40, wh) - 40 if rest.has(wh) else 0
        assert a % 2 == 0 and b % 2 == 0, (term,)
        key = (int(a) // 2, int(b) // 2)
        P[key] = P.get(key, 0) + complex(c)
    return {k: v for k, v in P.items() if abs(v) > 1e-15}


def VD_sources():
    """{(V, j, const): {tuple: poly}}: word form of V * D^(j) * (s4phi - s4eta), V in ('V0', 'V1'), j = 1, 2."""
    W = classical_words()
    V0S = 2 * SQ * cs(2, 2)[0] * cs(1, -1)[1]          # (s4phi - s4eta)/xi
    V1S = 4 * SQ * cs(1, 1)[0] * cs(2, -2)[1]          # (s4phi - s4eta) * 2 sigma/s
    out = {}
    for t, c in W.items():
        for vn, VS in (('V0', V0S), ('V1', V1S)):
            e = sp.expand(sp.expand(c * VS).subs(SQ**2, 2))
            e = sp.expand(e.subs({SQ**4: 4, SQ**2: 2}))
            assert not e.has(SQ), e
            for j in (1, 2):
                ej = e.coeff(Z, j)
                # split by constants: monomials in PI, L2, GC
                pol = sp.Poly(sp.expand(ej * PI), L2, GC)       # times PI: powers of PI 0, 1, 2
                parts = {'1': 0, '1/pi': 0, 'pi': 0, 'log2': 0, 'G/pi': 0}
                for (aL, aG), cc in pol.terms():
                    cc = sp.expand(cc)
                    for q in range(0, 3):
                        cq = cc.coeff(PI, q)
                        if cq == 0:
                            continue
                        if (aL, aG) == (0, 0):
                            name = {0: '1/pi', 1: '1', 2: 'pi'}[q]
                        elif (aL, aG) == (1, 0):
                            assert q == 1, (t, q); name = 'log2'
                        elif (aL, aG) == (0, 1):
                            assert q == 0, (t, q); name = 'G/pi'
                        else:
                            raise ValueError
                        parts[name] += cq
                for name, ex in parts.items():
                    if ex != 0:
                        P = to_poly(ex)
                        if P:
                            out.setdefault((vn, j, name), {})[t] = P
    return out


if __name__ == '__main__':
    # numerical check of the word form against FockExpansion.classical (values from ref_classical.jl)
    import mpmath as mp, sys
    mp.mp.dps = 30
    W = classical_words()
    lines = [l.split() for l in open('ref_classical.txt')]
    cotl = {'0': lambda t: 1, 's': mp.cot, 'c': lambda t: -mp.tan(t), 'p': lambda t: mp.cot(t + mp.pi / 4), 'm': lambda t: mp.cot(t + 3 * mp.pi / 4)}

    def Iw(wd, u):
        if wd == '':
            return mp.mpf(1)
        if len(wd) == 1:
            return mp.quad(cotl[wd](mp.mpf(0)) if False else cotl[wd], [0, u]) if wd != '0' else u
        if len(wd) == 2 and wd[0] == '0':
            a = wd[1]
            if a == '0':
                return u * u / 2
            return mp.quad(lambda t: t * cotl[a](t), [0, u])
        raise ValueError(wd)
    for row in lines:
        al, be = mp.mpf(row[0]), mp.mpf(row[1])
        phi = (al - be) / 4 + mp.pi / 8; eta = (al + be) / 4 - 3 * mp.pi / 8
        subs = {zh: mp.exp(1j * phi), wh: mp.exp(1j * eta), PI: mp.pi, L2: mp.log(2), GC: mp.catalan, SQ: mp.sqrt(2)}
        for zi, zval in enumerate((1, 2, 3)):
            tot = 0
            for t, c in W.items():
                cv = sp.lambdify((zh, wh, PI, L2, GC, SQ, Z), c, 'mpmath')(subs[zh], subs[wh], mp.pi, mp.log(2), mp.catalan, mp.sqrt(2), zval)
                tot += cv * Iw(t[0], phi) * Iw(t[1], eta) * Iw(t[2], phi + eta) * Iw(t[3], phi - eta)
            print("Z =", zval, "word form", mp.nstr(mp.re(tot), 20), "repo", row[2 + zi], "diff", mp.nstr(mp.re(tot) - mp.mpf(row[2 + zi]), 5))
