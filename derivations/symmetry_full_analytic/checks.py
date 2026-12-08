"""Checks for derivations/symmetry_full_analytic/README.md (exact; sympy).
usage: ~/.venvs/sao/bin/python checks.py > out_checks.txt
"""
import sympy as sp


def spin(j):
    d = 2 * j + 1
    e = sp.zeros(d, d)
    f = sp.zeros(d, d)
    for i in range(d - 1):
        m = j - i - 1  # e |m> = sqrt((j-m)(j+m+1)) |m+1>
        a = sp.sqrt((j - m) * (j + m + 1))
        e[i, i + 1] = a
        f[i + 1, i] = a
    return e, f


ok = True
# 1. Lemma Z: the ad-invariant part of f^k e^k acts on V_j by tr(f^k e^k)/dim, positive for j >= k/2 (integer j >= k).
for k in range(1, 7):
    vals = []
    for j in range(0, 9):
        e, f = spin(j)
        vals.append(sp.simplify((f**k * e**k).trace() / (2 * j + 1)))
    good = all(v > 0 for j, v in enumerate(vals) if 2 * j >= k) and all(v == 0 for j, v in enumerate(vals) if 2 * j < k)
    ok &= good
    print(f"[{'PASS' if good else 'FAIL'}] 1. Lemma Z, k={k}: tr(f^k e^k)/dim on V_j, j=0..8 = {vals}")

# 2. iota_Eul of a closed 1-form homogeneous of degree -1 is constant; its r1-odd component vanishes; residue at
#    infinity of the r1-odd primitive along a free line is zero.  Example: c = log((x1 + r1)/sqrt(x2^2 + x3^2)) (r1-odd,
#    degree 0, not in the field) and c = log r1 (trivial character, iota = 1).
x1, x2, x3, t = sp.symbols("x1 x2 x3 t")
r1 = sp.sqrt(x1**2 + x2**2 + x3**2)
for name, c, expect in [("log((x1+r1)/sqrt(x2^2+x3^2))", sp.log((x1 + r1) / sp.sqrt(x2**2 + x3**2)), 0),
                        ("log r1", sp.log(r1), 1)]:
    om = [sp.diff(c, v) for v in (x1, x2, x3)]
    iota = sp.simplify(x1 * om[0] + x2 * om[1] + x3 * om[2])
    good = iota == expect
    ok &= good
    print(f"[{'PASS' if good else 'FAIL'}] 2a. iota_Eul d({name}) = {iota}")
q0 = (sp.Rational(1, 2), sp.Rational(-2, 3), sp.Rational(3, 5))
p0 = (sp.Rational(2), sp.Rational(1, 3), sp.Rational(-1))
c = sp.log((x1 + r1) / sp.sqrt(x2**2 + x3**2))
sub = {x1: q0[0] + t * p0[0], x2: q0[1] + t * p0[1], x3: q0[2] + t * p0[2]}
dc = sum(sp.diff(c, v) * pv for v, pv in zip((x1, x2, x3), p0)).subs(sub)
lead = sp.limit(sp.simplify(dc * t), t, sp.oo)
good = lead == 0
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] 2b. t * d/dt c(q+tp) -> {lead} at infinity (zero residue of the r1-odd primitive)")

# 3. Lemma F, functions of q alone (3 variables): D a0 = 0 mod (T - E)
#    trivial case only: a = a0(q) of degree <= 3 must be constant (not a test of the lemma at positive rank).
qs = sp.symbols("q1:4")
ps = sp.symbols("p1:4")
E = sp.Rational(-3, 2)
mons = [m for m in sp.itermonomials(qs, 3)]
co0 = sp.symbols(f"a0_0:{len(mons)}")
a0 = sum(c_ * m for c_, m in zip(co0, mons))
Da = sum(p * sp.diff(a0, q) for p, q in zip(ps, qs))  # must vanish mod (T-E): degree 1 in p, so identically
eqs = sp.Poly(Da, *ps, *qs).coeffs()
sol = sp.solve(eqs, co0, dict=True)[0]
free = [c_ for c_ in co0 if c_ not in sol]
good = len(free) == 1
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] 3. flow-invariant functions of q alone on the shell: {len(free)} parameter (constants)")

# 4. Sector top equation is twisted: sigma = (xy - z^2)^(-1/2) solves the rank-0 top equation of S -> P^e
#    (H_Pe = H_S - 2 d_x - 2 d_y), but is not an intertwiner (Codex's example, re-derived).
x, y, z = sp.symbols("x y z", positive=True)
fu = sp.Function("f")(x, y, z)


def kin(g):  # -1/2 Delta_6 on invariants
    return -sp.Rational(1, 2) * (4 * x * sp.diff(g, x, 2) + 4 * y * sp.diff(g, y, 2) + (x + y) * sp.diff(g, z, 2)
                                 + 4 * z * sp.diff(g, x, z) + 4 * z * sp.diff(g, y, z) + 6 * sp.diff(g, x) + 6 * sp.diff(g, y))


sig = (x * y - z**2) ** sp.Rational(-1, 2)
res = sp.simplify(kin(sig * fu) - 2 * sp.diff(sig * fu, x) - 2 * sp.diff(sig * fu, y) - sig * kin(fu))
first = [sp.simplify(res.coeff(sp.diff(fu, v))) for v in (x, y, z)]
zero = sp.simplify(res.subs({sp.diff(fu, x): 0, sp.diff(fu, y): 0, sp.diff(fu, z): 0}) / fu)
good = all(c_ == 0 for c_ in first) and zero != 0
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] 4. S -> P^e: sigma = K^(-1/2): first-order terms {first}, zeroth-order remainder {zero} (nonzero)")
print("ALL PASS" if ok else "SOME FAIL")
