# usage: uv run --with matplotlib --with numpy python density_map.py   (after julia density_map.jl)
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import os
d = np.genfromtxt(os.path.join(os.path.dirname(__file__), "density_map.csv"), delimiter=",", names=True)
n = 400
q1 = d["q1"].reshape(n, n // 2); q2 = d["q2"].reshape(n, n // 2)
fig, axs = plt.subplots(1, 3, figsize=(16, 4.6), constrained_layout=True)
titles = ["V: 1/r1 x F_a(+)   (centre = arc start, dilogarithms)",
          "O: 1/r2 x F_a(+)   (opposite; elementary right of the dashed line)",
          "A: 1/r2 x F_r(1)   (antipodal; genus-one fibre integral)"]
for ax, key, title in zip(axs, ["V", "O", "A"], titles):
    z = d[key].reshape(n, n // 2)
    im = ax.pcolormesh(q1, q2, z, norm=LogNorm(vmin=0.05, vmax=50), cmap="viridis", shading="auto")
    th = np.linspace(0, np.pi, 200); ax.plot(np.cos(th), np.sin(th), color="0.5", lw=0.8)
    ax.plot([-1, 1], [0, 0], color="0.5", lw=0.8)
    for (x, y, s) in [(-1, 0, "-e1"), (1, 0, "+e1"), (0, 1, "e2")]:
        ax.plot([x], [y], "o", color="crimson", ms=5); ax.annotate(s, (x, y), textcoords="offset points", xytext=(4, 5))
    if key == "O": ax.plot([0, 0], [0, 1], "w--", lw=0.8)
    ax.set_aspect("equal"); ax.set_title(title, fontsize=10); ax.set_xlabel("q1"); ax.set_ylabel("q2"); ax.set_ylim(-0.05, 1.1)
fig.colorbar(im, ax=axs, label="areal density rho_0(q')  (weight 1; log scale)", shrink=0.8)
fig.suptitle("x-independent densities on the Coulomb disk:  L4+[V_c F_p] = (2 sqrt(cc)/pi^2) Int d^2q' rho_k(q') Z[c_k; q'](x)", fontsize=11)
fig.savefig(os.path.join(os.path.dirname(__file__), "density_map.png"), dpi=130)
