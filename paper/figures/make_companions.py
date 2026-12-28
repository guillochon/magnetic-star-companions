"""Size of the delay against the size of the photocenter orbit, with the loci of luminous companions. Reads analysis/companions/figdata.json; writes companions.pdf."""
import json

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
D = json.load(open(style.ROOT / "analysis/companions/figdata.json"))
B, V, G = style.PALETTE[:3]
fig, ax = plt.subplots(figsize=(style.COLUMN, 1.05 * style.COLUMN))
ax.axhline(1, color=style.INK, lw=0.8, ls=":", label="no light")
for n, ls, lab in ((1, "-", "one star"), (2, "--", "close pair")):
    for m, lw, a in (("2.0", 0.6, 0.45), ("2.5", 1.3, 1), ("3.2", 0.6, 0.45)):
        c = D["loci"][f"{m}_{n}"]
        A, k = np.array(c["A"], float), np.array(c["k"], float)
        ok = (A > 0) & (k > 0)
        ax.plot(A[ok], k[ok], color=style.MUTED, lw=lw, ls=ls, alpha=a, label=lab if m == "2.5" else None)
SETS = (("undecided", "D", style.PALETTE[4], "undecided"), ("faint", "o", B, "faint companion"), ("bright", "s", V, "bright companion"), ("heavy", "^", G, "too heavy for one star"))
for g, mk, col, lab in SETS:
    for i, s in enumerate([s for s in D["stars"] if s["group"] == g]):
        ax.errorbar(s["A"], s["k"], xerr=[[s["A"] - s["Alo"]], [s["Ahi"] - s["A"]]], yerr=[[s["k"] - s["klo"]], [s["khi"] - s["k"]]], fmt=mk, color=col, ms=3.5, elinewidth=0.7, alpha=0.55 if g == "undecided" else 1, label=lab if i == 0 else None)
ax.set_xlim(0.05, 0.55)
ax.set_ylim(0, 3.6)
ax.set_xlabel(r"Size of the photocenter orbit, $\mathcal{A}$")
ax.set_ylabel(r"Measured / predicted delay, $|k|$")
h, lb = ax.get_legend_handles_labels()
ax.legend(h, lb, loc="lower center", bbox_to_anchor=(0.45, 1.01), ncol=2, **style.LEGEND)
style.save(fig, "companions")
