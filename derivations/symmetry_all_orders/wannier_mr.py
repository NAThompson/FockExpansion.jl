"""Classical side: the Wannier (e-Z-e collinear, r1 = r2) Darboux point of zero-angular-momentum
helium and the Morales-Ramis numbers (README section 5).

(a) lambda's from the reduced potential on the shape sphere,  lambda = 1 - 4 v''/v,
    v = rho V as a function of the unit vector w/|w|, against the closed forms
        lambda_W = -8Z/(4Z-1)   (in the collinear plane, w1 direction)
        lambda_b =  4Z/(4Z-1)   (bending, w3 direction)
(b) the normal variational equation of the REDUCED system  H = 2|w||p|^2 + V(w)  along the
    homothetic orbit is  y'' = -lambda mu rho^-3 y,  y = rho * (angular displacement),
    rho'' = -mu/rho^2, mu = -v0:  full nonlinear integration with a 1e-25 displacement against
    the linear equation.
(c) table for k = -1:  lambda in {1, 0, -2, -5, ...}  <=>  9 - 8 lambda = (odd integer)^2;
    monodromy of the Gauss equation  z(1-z) y'' + (2 - 5z/2) y' - (lambda/2) y = 0  (Yoshida's
    variable): tr [M0, M1] = 2 iff reducible.
(d) for which Z the criterion applies.
"""
import mpmath as mp

mp.mp.dps = 40


def V(w, Z, lam=1):
    s = mp.sqrt(w[0] ** 2 + w[1] ** 2 + w[2] ** 2)
    r1, r2, r12 = mp.sqrt((s + w[0]) / 2), mp.sqrt((s - w[0]) / 2), mp.sqrt(s - w[1])
    return -Z / r1 - Z / r2 + lam / r12


def lambdas(Z):
    v = lambda w: V(w, Z)  # |w| = 1 -> rho = 1
    v0 = v([0, -1, 0])
    v11 = mp.diff(lambda s: v([mp.sin(s), -mp.cos(s), 0]), 0, 2)
    v33 = mp.diff(lambda s: v([0, -mp.cos(s), mp.sin(s)]), 0, 2)
    g1 = mp.diff(lambda s: v([mp.sin(s), -mp.cos(s), 0]), 0, 1)
    g3 = mp.diff(lambda s: v([0, -mp.cos(s), mp.sin(s)]), 0, 1)
    return v0, 1 - 4 * v11 / v0, 1 - 4 * v33 / v0, g1, g3


print("(a) Wannier point w/|w| = (0,-1,0):")
for Z in (1, 2, 3, mp.mpf(5) / 12, 10**6):
    v0, lW, lb, g1, g3 = lambdas(Z)
    Zm = mp.mpf(Z)
    print(f"  Z={mp.nstr(Zm, 8):>9s}  grad = ({mp.nstr(g1, 3)}, {mp.nstr(g3, 3)})"
          f"  lambda_W = {mp.nstr(lW, 25)}  (err {mp.nstr(lW + 8 * Zm / (4 * Zm - 1), 3)})"
          f"  lambda_b = {mp.nstr(lb, 25)}  (err {mp.nstr(lb - 4 * Zm / (4 * Zm - 1), 3)})")
    print(f"             9-8 lambda_W = {mp.nstr(9 - 8 * lW, 20)}   9-8 lambda_b = {mp.nstr(9 - 8 * lb, 20)}"
          f"   sqrt: {mp.nstr(mp.sqrt(9 - 8 * lW), 15)}, {mp.nstr(mp.sqrt(9 - 8 * lb), 15)}")

print("(b) normal variational equation of the reduced system, Z = 2:")
Z = 2
mp.mp.dps = 40
eps = mp.mpf(10) ** -25


def rhs(t, y):
    w, p = y[:3], y[3:]
    s = mp.sqrt(sum(x * x for x in w))
    pp = sum(x * x for x in p)
    r1, r2, r12 = mp.sqrt((s + w[0]) / 2), mp.sqrt((s - w[0]) / 2), mp.sqrt(s - w[1])
    sh = [x / s for x in w]  # grad |w|
    gV = [Z / r1**3 * (sh[i] + (i == 0)) / 4 + Z / r2**3 * (sh[i] - (i == 0)) / 4 - (sh[i] - (i == 1)) / (2 * r12**3)
          for i in range(3)]
    return [4 * s * p[i] for i in range(3)] + [-2 * pp * w[i] / s - gV[i] for i in range(3)]


v0, lW, lb, _, _ = lambdas(Z)
mu = -v0
for name, idx, lam_ in (("w1 (lambda_W)", 0, lW), ("w3 (lambda_b)", 2, lb)):
    w0 = [mp.mpf(0), mp.mpf(-1), mp.mpf(0)]
    w0[idx] = eps
    nrm = mp.sqrt(sum(x * x for x in w0))
    w0 = [x / nrm for x in w0]
    full = mp.odefun(rhs, 0, w0 + [mp.mpf(0)] * 3, tol=mp.mpf(10) ** -32)
    lin = mp.odefun(lambda t, y: [y[1], -mu / y[0] ** 2, y[3], -lam_ * mu * y[2] / y[0] ** 3], 0,
                    [mp.mpf(1), mp.mpf(0), eps, mp.mpf(0)], tol=mp.mpf(10) ** -32)
    for T in (mp.mpf("0.2"), mp.mpf("0.4")):  # collision at t = 0.499
        yf = full(T)
        s = mp.sqrt(sum(x * x for x in yf[:3]))
        rho = mp.sqrt(s)
        yl = lin(T)
        print(f"  {name}: t={mp.nstr(T, 2)}  rho = {mp.nstr(rho, 12)} (linear {mp.nstr(yl[0], 12)})"
              f"  rho*dw/eps = {mp.nstr(rho * yf[idx] / s / eps, 18)}  linear: {mp.nstr(yl[2] / eps, 18)}"
              f"  rel.diff {mp.nstr(abs(rho * yf[idx] / s - yl[2]) / abs(yl[2]), 3)}")

print("(c) monodromy of z(1-z)y'' + (2 - 5z/2)y' - (lambda/2)y = 0 at base point 1/2:")
mp.mp.dps = 30


def loop(lam_, centre):
    def f(s, y):
        z = centre + (mp.mpf(1) / 2 - centre) * mp.expjpi(2 * s)
        dz = (mp.mpf(1) / 2 - centre) * 2j * mp.pi * mp.expjpi(2 * s)
        return [y[1] * dz, (-(2 - 5 * z / 2) * y[1] + lam_ / 2 * y[0]) / (z * (1 - z)) * dz]

    cols = []
    for y0 in ([1, 0], [0, 1]):
        sol = mp.odefun(f, 0, [mp.mpc(v) for v in y0], tol=mp.mpf(10) ** -22)
        cols.append(sol(1))
    return mp.matrix([[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]])


for lam_, tag in ((mp.mpf(-16) / 7, "lambda_W(Z=2) = -16/7"), (mp.mpf(8) / 7, "lambda_b(Z=2) = 8/7"),
                  (mp.mpf(-8) / 3, "lambda_W(Z=1) = -8/3"), (mp.mpf(4) / 3, "lambda_b(Z=1) = 4/3"),
                  (mp.mpf(-2), "-2 (Kepler, in table)"), (mp.mpf(1), "1 (in table)"),
                  (mp.mpf(0), "0 (in table)"), (mp.mpf(-5), "-5 (in table)")):
    M0, M1 = loop(lam_, mp.mpf(0)), loop(lam_, mp.mpf(1))
    com = M0 * M1 * M0 ** -1 * M1 ** -1
    Minf = (M0 * M1) ** -1
    tr = com[0, 0] + com[1, 1]
    # normalise the trace at infinity by the determinant: eigenvalue ratio e^{2 pi i (a-b)}
    ti = (Minf[0, 0] + Minf[1, 1]) ** 2 / mp.det(Minf)
    pred = 4 * mp.cos(mp.pi * mp.sqrt(9 - 8 * lam_) / 2) ** 2
    print(f"  lambda = {tag:24s} tr[M0,M1] - 2 = {mp.nstr(tr - 2, 8):>24s}   tr(Minf)^2/det = "
          f"{mp.nstr(ti, 12)}  (4cos^2(pi sqrt(9-8 lambda)/2) = {mp.nstr(pred, 12)})")

print("(d) exceptional Z:  9 - 8 lambda_W = (100Z-9)/(4Z-1) = (2m+1)^2  <=>  Z = 1/4 + 1/((m+3)(m-2)), m >= 3:")
print("    ", [str(mp.mpf(1) / 4 + mp.mpf(1) / ((m + 3) * (m - 2))) for m in range(3, 7)], " all <= 5/12;")
print("     9 - 8 lambda_b = (4Z-9)/(4Z-1) < 1 for Z > 1/4, never an odd square.  Z -> infinity: lambda_W -> -2,"
      " lambda_b -> 1 (two independent Kepler problems, both in the table).")
