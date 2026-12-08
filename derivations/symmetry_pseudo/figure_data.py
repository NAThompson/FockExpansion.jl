"""Data for figure.py: one leaf {p, L fixed}, orbits labelled by the shear gamma; vanishing-cycle periods of the
mixed second-order source for several leading symbols f.   ~/.venvs/sao/bin/python figure_data.py -> out_figure_data.json"""
import json
import numpy as np
import sympy as sp
from periods import omega_of_f, lam, integrate, kick, leaf_point, orbit_data, contour_v, contour_b, P1, P2, PS, Lsym, ARGS

rng = np.random.default_rng(2)
p = rng.normal(size=6).astype(complex)
q0 = rng.normal(size=6) + 0.6j * rng.normal(size=6)
pi_ = P1.cross(P2)
cands = {
    "p1_x  (asymptotic momentum)": PS[0],
    "p1²/2  (one-electron energy)": P1.dot(P1) / 2,
    "(p1×p2)_z/|p1×p2|": pi_[2] / sp.sqrt(pi_.dot(pi_)),
    "(p1×L)_x  (Runge–Lenz-like)": P1.cross(Lsym)[0],
}
gam = np.linspace(-2.0, 2.0, 161)
OFF = 0.9j  # imaginary part of the shear: keeps the roots of r12² off the segment between the roots of r1² (c stays one class)
data = {"gamma": gam.tolist(), "series": {}, "p": [float(x.real) for x in p]}
funcs = {}
for name, f in cands.items():
    om, u, w2 = omega_of_f(f)
    funcs[name] = (lam(om), [sp.lambdify(ARGS, x, "numpy") for x in u], [sp.lambdify(ARGS, x, "numpy") for x in w2])
    data["series"][name] = []
for g in gam:
    q = leaf_point(q0, p, 0.3, -0.2, g + OFF)
    K = kick(q, p)
    args = list(q) + list(p) + [1, 1]
    for name, (fo, fu, fw) in funcs.items():
        un = np.array([complex(x(*args)) for x in fu])
        wn = np.array([complex(x(*args)) for x in fw])
        data["series"][name].append(abs(un @ K[:3] + wn @ K[3:]))
# spot check of the gradient formula against the direct period at three orbits
for g in (-1.3, 0.2, 1.7):
    q = leaf_point(q0, p, 0.3, -0.2, g + OFF)
    for name, (fo, fu, fw) in funcs.items():
        Pi = integrate([fo], q, p)[0]
        i = int(np.argmin(abs(gam - g)))
        assert abs(abs(Pi) - data["series"][name][i]) < 1e-8 * (1 + abs(Pi)), (name, g)
# t-plane of the orbit gamma = 0.6
q = leaf_point(q0, p, 0.3, -0.2, 0.6 + OFF)
a, t1, A, t12 = orbit_data(q, p)
tv = contour_v(q, p, n=400)[0]
tb = contour_b(q, p, n=400)[0]
data["plane"] = {"rootsQ1": [[z.real, z.imag] for z in t1], "rootsQ12": [[z.real, z.imag] for z in t12],
                 "cv": [[z.real, z.imag] for z in tv], "cb": [[z.real, z.imag] for z in tb]}
json.dump(data, open("out_figure_data.json", "w"))
mx = max(np.max(np.abs(np.diff(v))) for v in data["series"].values())
print("largest step between neighbouring orbits:", mx)
print("ok", {k: (min(v), max(v)) for k, v in data["series"].items()})
