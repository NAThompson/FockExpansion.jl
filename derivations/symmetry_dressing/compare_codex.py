"""Compare the exact resonance coefficients R2 h (this folder, dressing.py) with Codex's independent tables
(codex/resonance_exact.json: different bases, different integration code). Exact (sympy)."""
import json
import sympy as sp
from sectors import *
from dressing import R2, Z1, Z2, lam

A, B, C = sp.symbols("A B C")
loc = {"A": A, "B": B, "C": C, "pi": sp.pi}
sub = {A: r1**2, B: r2**2, C: C12}
d = json.load(open("codex/resonance_exact.json"))
seeds = {"1": ("S", 0, sp.Integer(1)), "C": ("S", 2, C12), "A-B": ("S", 2, r1**2 - r2**2),
         "x": ("P", 1, (sp.Integer(1), sp.Integer(0))), "y": ("P", 1, (sp.Integer(0), sp.Integer(1)))}
cpl = {"Z1^2": Z1**2, "Z1Z2": Z1 * Z2, "Z2^2": Z2**2, "Z1lambda": Z1 * lam, "Z2lambda": Z2 * lam, "lambda^2": lam**2}
out = []
for name, (sector, n, h) in seeds.items():
    mine = R2(h, sector, n)[0]
    theirs = None
    for pair, co in d[name]["pairs"].items():
        if pair == "E":
            assert all(sp.sympify(c, locals=loc) == 0 for c in co); continue
        for c, b in zip(co, d[name]["basis"]):
            b = sp.sympify(b, locals=loc)
            b = tuple(sp.expand(sp.sympify(x).subs(sub)) for x in b) if sector == "P" else sp.expand(b.subs(sub))
            term = mul(cpl[pair] * sp.sympify(c, locals=loc), b)
            theirs = term if theirs is None else add(theirs, term)
    ok = iszero(add(mine, mul(-1, theirs)))
    s = f"seed {name:4s} ({sector}, n = {n}): R2 h (Claude) == B_h (Codex), all coupling pairs, exact: {ok}"
    print(s); out.append(s)
open("out_compare_codex.txt", "w").write("\n".join(out) + "\n")
