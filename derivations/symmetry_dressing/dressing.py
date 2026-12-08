"""Helium dressing Phi through second order on the S and P° sectors, exactly.

H = -1/2 Delta + V - E,  V = -Z1/r1 - Z2/r2 + lam/r12.   Phi h = h + u1 + u2 + ...,
Delta u1 = 2 V h,   Delta u2 = 2 V u1 - 2 E h   (u_j homogeneous of degree n + j, with logs at resonance).
Per coupling pair the script (i) solves in the ring Q[r1, r2, r12] when possible, (ii) reports when the ring
ansatz is inconsistent, (iii) computes the resonance R2 h := coefficient of rho^(n+2) ln(rho) in Phi h
     R2 h = Proj_{H_(n+2)} [2 V u1 - 2 E h] / (2n + 8)
exactly (rationals and 1/pi) by integration over S^5.
Controls: Fock's psi21; Liverts-Barnea psi42 = (1/2) R2 R2 1; the pairs Z1^2, Z1 Z2, Z2^2, lam^2, E give zero.
"""
import sympy as sp
from sectors import *

Z1, Z2, lam, E = sp.symbols("Z1 Z2 lam E")
out = []
def say(s=""):
    print(s, flush=True); out.append(s)

PAIRS = {"Z1": (-1 / r1, r1), "Z2": (-1 / r2, r2), "lam": (1 / r12, r12)}  # coupling: (potential, radical)
CPL = {"Z1": Z1, "Z2": Z2, "lam": lam}


def poly_ansatz(sector, deg, pref):
    ms = sector_monos(sector, deg)
    return (lambda c: mul(pref, lincomb(c, ms))), len(ms)


def phi1(h, sector, n):
    """First order, per coupling: u = radical x polynomial of degree n."""
    u = {}
    for k, (pot, rad) in PAIRS.items():
        build, m = poly_ansatz(sector, n, rad)
        u[k] = solve_lin(build, m, mul(2 * pot, h))
        assert u[k] is not None and iszero(add(lap(u[k]), mul(-2 * pot, h)))
    return u


def source2(u1, a, b):
    """Second-order source for the coupling pair (a, b), per unit couplings."""
    if a == b:
        return mul(2 * PAIRS[a][0], u1[a])
    return add(mul(2 * PAIRS[a][0], u1[b]), mul(2 * PAIRS[b][0], u1[a]))


def phi2_ring(u1, sector, n, a, b):
    """Try u2 = (product of the two radicals) x polynomial; None if inconsistent."""
    pref = sp.Integer(1) if a == b else PAIRS[a][1] * PAIRS[b][1]
    deg = n + 2 if a == b else n
    build, m = poly_ansatz(sector, deg, pref)
    return solve_lin(build, m, source2(u1, a, b))


def R2(h, sector, n, basis=None, verbose=False):
    """Resonance: element of H_(n+2) (symbolic in couplings) and the per-pair coefficient table."""
    u1 = phi1(h, sector, n)
    basis = basis or harmonics(sector, n + 2)
    tot = None
    table = {}
    keys = list(PAIRS)
    for i, a in enumerate(keys):
        for b in keys[i:]:
            co = project(source2(u1, a, b), basis)
            co = [sp.simplify(x / (2 * n + 8)) for x in co]
            table[(a, b)] = co
            term = mul(CPL[a] * CPL[b], lincomb(co, basis))
            tot = term if tot is None else add(tot, term)
    table[("E", "")] = [sp.simplify(x / (2 * n + 8)) for x in project(mul(-2, h), basis)]
    return tot, table, u1, basis


def show(e):
    return str(sp.factor(sp.together(e))) if not isinstance(e, tuple) else "(" + ", ".join(str(sp.factor(sp.together(c))) for c in e) + ")"


if __name__ == "__main__":
    one = sp.Integer(1)
    q2 = (sp.Integer(0), one)   # P°: the vector q2
    q1 = (one, sp.Integer(0))
    cases = [("S", 0, one, "1"), ("P", 1, q2, "q2"), ("P", 1, q1, "q1"), ("S", 2, C12, "q1.q2"),
             ("S", 2, r1**2 - r2**2, "r1^2-r2^2")]
    store = {}
    for sector, n, h, name in cases:
        say(f"=== sector {sector}{'°' if sector == 'P' else ''}, h = {name} (degree {n}) ===")
        tot, table, u1, basis = R2(h, sector, n)
        store[name] = (tot, table, u1, basis)
        for k in PAIRS:
            say(f"  Phi^1 [{k}] = {CPL[k]} * {show(u1[k])}")
        say(f"  basis of harmonic degree-{n+2} sector polynomials: " + "; ".join(show(b) for b in basis))
        for (a, b), co in table.items():
            ring = None
            if a != "E":
                ring = phi2_ring(u1, sector, n, a, b)
                if ring is not None:
                    assert iszero(add(lap(ring), mul(-1, source2(u1, a, b))))
            zero = all(x == 0 for x in co)
            say(f"  pair {a+' '+b:8s}: residue coefficients {co}   "
                + ("" if a == "E" else f"ring solution: {'yes: ' + show(ring) if ring is not None else 'NO (ansatz inconsistent)'}"))
            if a != "E":
                assert zero == (ring is not None), "residue and ring solvability disagree"
        say(f"  R2 h = coefficient of rho^{n+2} ln rho = {show(tot)}")
        say()

    # controls and consequences
    tot0 = store["1"][0]
    fock = -(Z1 + Z2) * lam * (sp.pi - 2) / (3 * sp.pi) * C12
    sym = sp.simplify(tot0.subs({Z2: Z1}) - fock.subs({Z2: Z1}))
    say(f"control (Fock): R2 1 at Z1 = Z2 = Z equals -2 Z lam (pi-2)/(3 pi) q1.q2: {sym == 0}")
    say(f"   R2 1 for general Z1, Z2: {show(tot0)}")
    # psi42 = 1/2 R2 R2 1 at Z1 = Z2 = Z, lam = 1, vs Liverts-Barnea Z^2 (pi-2)(5 pi-14)/(180 pi^2) (rho^4 - 8 |q1 x q2|^2)
    Zs = sp.symbols("Z")
    h2 = sp.expand(tot0.subs({Z1: Zs, Z2: Zs, lam: 1}))
    c2 = sp.simplify(h2 / C12)
    totC = store["q1.q2"][0].subs({Z1: Zs, Z2: Zs, lam: 1})
    psi42 = sp.expand(sp.Rational(1, 2) * c2 * totC)
    cross2 = r1**2 * r2**2 - C12**2
    LB = Zs**2 * (sp.pi - 2) * (5 * sp.pi - 14) / (180 * sp.pi**2) * (RHO2**2 - 8 * cross2)
    say(f"control (Liverts-Barnea): psi42 = (1/2) R2 R2 1 = Z^2 (pi-2)(5pi-14)/(180 pi^2) (rho^4 - 8|q1xq2|^2): "
        f"{sp.simplify(sp.expand(psi42 - LB)) == 0}")
    say(f"   psi42 computed = {show(psi42)}")
    bad = sp.simplify(sp.expand(psi42 - LB.subs(14, 13))) == 0
    say(f"   control with 5pi-13 (must be False): {bad}")
    # [d/dq1, R2] on 1 and the P° resonance of q2:  d_{q1}(R2 1) = c q2 + ...
    say()
    say("obstruction data (leading parts, independent of the choice of Phi):")
    say(f"   [d_q1, R2] 1 = d_q1 (R2 1) = (coefficient of q1.q2 in R2 1) q2 + (coefficient of r1^2 - r2^2) 2 q1  != 0 iff (Z1 or Z2) lam != 0")
    say(f"   R2 q2 = {show(store['q2'][0])}")
    say(f"   R2 q1 = {show(store['q1'][0])}")
    open("out_dressing.txt", "w").write("\n".join(out) + "\n")
