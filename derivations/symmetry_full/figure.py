"""Number of symmetry operators of order <= n modulo AH on R^6, as the couplings are switched on.
Data: machine-readable block of out_dimensions.txt (brute_force_r6.py, first_order_r6.py).
usage: ~/.venvs/r4/bin/python figure.py (needs matplotlib)   ->  symmetry_full.png
"""
import os
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
rows = {}
with open(os.path.join(HERE, "out_dimensions.txt")) as f:
    block = f.read().split("machine-readable")[1].splitlines()[1:]
for line in block:
    parts = line.strip().split(",")
    if len(parts) == 4:
        rows[parts[0]] = [1] + [int(v) for v in parts[1:]]

series = [  # (key, label, colour)  -- fixed categorical order
    ("kinetic", "no potential, E = 0  (conformal)", "#2a78d6"),
    ("E", "no potential, E ≠ 0  (Euclidean)", "#eb6834"),
    ("Z1", "one Coulomb term  (Z₁ or λ)", "#1baf7a"),
    ("Z1Z2", "two nuclei, λ = 0", "#eda100"),
    ("helium", "nucleus + e–e  (Z₁λ ≠ 0, helium):  U(so(3))", "#e87ba4"),
]
fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=200)
fig.patch.set_facecolor("#fcfcfb")
ax.set_facecolor("#fcfcfb")
n = [0, 1, 2, 3]
for key, label, col in series:
    y = rows[key]
    ax.plot(n, y, color=col, lw=2, marker="o", ms=6, mec="#fcfcfb", mew=1.5, label=label)
    ax.annotate(str(y[-1]), (3, y[-1]), xytext=(8, 0), textcoords="offset points", va="center",
                fontsize=9, color="#0b0b0b")
ax.set_yscale("log")
ax.set_xticks(n)
ax.set_xlim(-0.15, 3.45)
ax.set_xlabel("differential order ≤ n", color="#52514e")
ax.set_ylabel("symmetry operators modulo AH", color="#52514e")
ax.set_title("Full two-electron operator on ℝ⁶: symmetries per order as couplings are switched on",
             fontsize=10, color="#0b0b0b", loc="left")
ax.grid(True, which="major", color="#e4e3df", lw=0.6)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color("#c3c2b7")
ax.tick_params(colors="#52514e")
ax.legend(frameon=False, fontsize=8.5, loc="upper left", labelcolor="#0b0b0b")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "symmetry_full.png"), facecolor=fig.get_facecolor())
