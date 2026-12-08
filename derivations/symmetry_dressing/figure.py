"""Figure: where the logarithms of the dressing come from (run with ~/.venvs/r4/bin/python)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = json.load(open("out_figure_data.json"))
ink, muted, accent, grid = "#1f2328", "#6b7280", "#2b6cb0", "#e5e7eb"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": muted, "axes.labelcolor": ink, "xtick.color": muted, "ytick.color": muted})
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.3), gridspec_kw={"width_ratios": [1.25, 1]})

M = np.array(d["rms"])
pairs = ["Z₁²", "Z₁Z₂", "Z₂²", "λ²", "E", "Z₁λ", "Z₂λ"]
seeds = ["1  (S)", "q1·q2  (S)", "r1²−r2²  (S)", "q1  (P°)", "q2  (P°)"]
a.imshow(M, cmap="Blues", vmin=0, vmax=M.max() * 1.25, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M[i, j]
        a.text(j, i, "0" if v == 0 else f"{v:.3f}", ha="center", va="center", color=muted if v == 0 else ("white" if v > 0.6 * M.max() else ink), fontsize=9)
a.set_xticks(range(len(pairs)), pairs); a.set_yticks(range(len(seeds)), seeds)
a.set_xticks(np.arange(-.5, len(pairs)), minor=True); a.set_yticks(np.arange(-.5, len(seeds)), minor=True)
a.grid(which="minor", color="white", lw=2); a.tick_params(which="both", length=0)
a.axvline(4.5, color=ink, lw=1)
for s in a.spines.values(): s.set_visible(False)
a.set_xlabel("coupling pair of the second-order source")
a.set_ylabel("harmonic seed h")
a.set_title("Resonance R₂h (coefficient of ρⁿ⁺² ln ρ in Φh), rms on S⁵ / rms of h\nexact zeros: one centre, or two commuting centres;  non-zero only for Zλ", fontsize=10, color=ink, loc="left")

L = d["leading"]
p = np.arange(len(L))
b.semilogy(p, L, "-o", color=accent, lw=2, ms=7, mec="white", mew=1.5)
for x, y in zip(p, L):
    b.annotate(f"ψ$_{{{2*x},{x}}}$" if x else "ψ$_{00}$ = 1", (x, y), textcoords="offset points", xytext=(8, 6), color=ink, fontsize=9)
b.set_xticks(p); b.set_xlabel("p  (power of ln ρ, at degree ρ$^{2p}$)")
b.set_ylabel("rms on S⁵ of ψ$_{2p,p}$ = R₂ᵖ1 / p!   (Z = 2, λ = 1)")
b.grid(True, color=grid, lw=0.8); b.set_axisbelow(True)
for s in ("top", "right"): b.spines[s].set_visible(False)
b.text(0.03, 0.06, "hydrogen, two nuclei (λ = 0), free:\nall ψ$_{k,p}$ with p ≥ 1 vanish (N = 0)", transform=b.transAxes, color=muted, fontsize=9)
b.set_title("Leading logs of helium Φ(1): Nᵖ1 ≠ 0 for p ≤ 4 (exact)\nN = ∂/∂ln ρ, the monodromy logarithm", fontsize=10, color=ink, loc="left")
fig.tight_layout()
fig.savefig("symmetry_dressing.png", dpi=170)
