"""Data for the figure: rms on S^5 of the resonance R2 h per coupling pair, and of the leading logs."""
import json, re
import sympy as sp
from sectors import *
from dressing import R2, PAIRS

one, zero = sp.Integer(1), sp.Integer(0)
seeds = [("1", "S", 0, one), ("q1.q2", "S", 2, C12), ("r1^2-r2^2", "S", 2, r1**2 - r2**2), ("q1", "P", 1, (one, zero)), ("q2", "P", 1, (zero, one))]
norm = lambda F: sp.sqrt(inner(F, F) / sphere_int(one))
data = {"seeds": [s[0] for s in seeds], "pairs": ["Z1 Z1", "Z1 Z2", "Z2 Z2", "lam lam", "E", "Z1 lam", "Z2 lam"], "rms": []}
for name, sector, n, h in seeds:
    tot, table, u1, basis = R2(h, sector, n)
    row = []
    for p in data["pairs"]:
        a, b = (p.split() + [""])[:2]
        co = table[(a, b)]
        row.append(float(norm(lincomb(co, basis)) / norm(h)) if any(c != 0 for c in co) else 0.0)
    data["rms"].append(row)
data["leading"] = [1.0] + [float(x) for x in re.findall(r"rms on S\^5 at Z = 2: ([0-9.E+-]+)", open("out_leading_logs.txt").read())]
json.dump(data, open("out_figure_data.json", "w"), indent=1)
print(data)
