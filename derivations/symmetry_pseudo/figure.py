"""Figure: the elliptic curve of one free orbit and the non-vanishing period that obstructs s².
~/.venvs/r4/bin/python figure.py  (needs out_figure_data.json from figure_data.py)  -> symmetry_pseudo.png"""
import json
import os
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "out_figure_data.json")))
BG, INK, MUTE, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
cols = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(11.2, 4.9), dpi=200, gridspec_kw={"width_ratios": [1, 1.45]})
fig.patch.set_facecolor(BG)
for ax in (ax0, ax1):
    ax.set_facecolor(BG)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#c3c2b7")
    ax.tick_params(colors=MUTE, labelsize=8)

pl = d["plane"]
cv, cb = np.array(pl["cv"]), np.array(pl["cb"])
r1, r12 = np.array(pl["rootsQ1"]), np.array(pl["rootsQ12"])
ax0.plot(*np.vstack([cv, cv[:1]]).T, color=INK, lw=2, label="cycle c (around the roots of r1²)")
ax0.plot(*np.vstack([cb, cb[:1]]).T, color=MUTE, lw=1.4, ls=(0, (4, 3)), label="second cycle")
ax0.plot(r1[:, 0], r1[:, 1], "o", ms=8, color=cols[0], mec=BG, mew=1.5, label="r1(t)² = 0")
ax0.plot(r12[:, 0], r12[:, 1], "s", ms=8, color=cols[1], mec=BG, mew=1.5, label="r12(t)² = 0")
ax0.set_aspect("equal", adjustable="datalim")
ax0.set_xlabel("Re t", color=MUTE, fontsize=9)
ax0.set_ylabel("Im t", color=MUTE, fontsize=9)
ax0.set_title("One complex free orbit q + tp:\nthe curve y² = r1(t)² r12(t)² has genus 1", fontsize=9.5, color=INK, loc="left")
ax0.legend(frameon=False, fontsize=7.5, labelcolor=INK, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
ax0.grid(True, color=GRID, lw=0.6)

g = np.array(d["gamma"])
for (name, y), c in zip(d["series"].items(), cols):
    ax1.plot(g, y, color=c, lw=2, label=name)
ax1.axhline(0, color=INK, lw=2)
ax1.annotate("any F(L):  0 on every orbit      nucleus 2 in place of e–e repulsion:  0 for every symbol",
             (g[0], 0), xytext=(2, -12), textcoords="offset points", fontsize=7.5, color=INK)
ax1.set_ylim(-0.3, 1.3 * max(max(v) for v in d["series"].values()))
ax1.set_xlabel("orbit label γ  (orbits with the same p and L; shear q → q + (γ + 0.9i)(p2, p1))", color=MUTE, fontsize=9)
ax1.set_ylabel("|∮_c (source of s²) dt|  /  Z₁λ", color=MUTE, fontsize=9)
ax1.set_title("Period of the Z₁λ term over c, by leading symbol s⁰ = f:\nnonzero ⇒ s² needs an elliptic integral (not algebraic)",
              fontsize=9.5, color=INK, loc="left")
ax1.grid(True, color=GRID, lw=0.6)
ax1.legend(frameon=False, fontsize=8, labelcolor=INK, loc="upper center", ncol=2)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "symmetry_pseudo.png"), facecolor=BG)
