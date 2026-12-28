"""Ratio of measured to predicted motion: timing and DR4 epoch velocities. Reads analysis/final_table.csv, krv4.csv; writes ratio.pdf."""
import csv

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
A = style.ROOT / "analysis"
F = list(csv.DictReader(open(A / "final_table.csv")))
V = {r["Name"]: r for r in csv.DictReader(open(A / "krv4.csv")) if r["ctl"] == "False"}
F.sort(key=lambda r: -float(r["ek"]))
fig, ax = plt.subplots(figsize=(style.COLUMN, 1.25 * style.COLUMN))
ax.axvline(1, color=style.MUTED, lw=0.8)
ax.axvline(0, color=style.MUTED, lw=0.5, ls=":")
for i, r in enumerate(F):
    s = np.sign(float(r["k"]))
    ax.errorbar(s * float(r["k"]), i + 0.13, xerr=float(r["ek"]), fmt="o", color=style.PALETTE[0], elinewidth=0.7, label="timing" if i == 0 else None)
    v = V.get(r["Name"])
    if v:
        ax.errorbar(s * float(v["k4"]), i - 0.17, xerr=float(v["e4"]), fmt="s", mfc="white", color=style.PALETTE[1], elinewidth=0.7, label="velocity" if i == 0 else None)
ax.set_yticks(range(len(F)))
ax.set_yticklabels([r["Name"].split(".")[0] for r in F])
ax.tick_params(axis="y", which="minor", left=False, right=False)
ax.set_xlim(-2.6, 3.6)
ax.set_ylim(-0.7, len(F) - 0.3)
ax.set_xlabel("Measured / predicted amplitude")
ax.legend(loc="lower left", **style.LEGEND)
style.save(fig, "ratio")
