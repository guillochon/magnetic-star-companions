"""Cumulative p-values for the true and swapped orbits. Reads analysis/swap.csv and blind.csv; writes pvalues.pdf."""
import csv

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
A = style.ROOT / "analysis"
E = [r for r in csv.DictReader(open(A / "blind.csv")) if r["elig"] == "True"]
order = [r["tic"] for r in E]
own = np.sort([float(r["p"]) for r in E])
sw = np.sort([float(r["p"]) for r in csv.DictReader(open(A / "swap.csv")) if order.index(r["tic"]) != int(r["j"])])
fig, ax = plt.subplots(figsize=(style.COLUMN, 0.75 * style.COLUMN))
g = np.logspace(-4, 0, 100)
ax.plot(g, g, color=style.MUTED, ls="--", label="uniform")
ax.step(sw, np.arange(1, sw.size + 1) / sw.size, where="post", color=style.PALETTE[1], label=f"orbits of other stars ({sw.size})")
ax.step(np.r_[own, 1], np.r_[np.arange(1, own.size + 1) / own.size, 1], where="post", color=style.PALETTE[0], lw=1.4, label=f"own orbits ({own.size})")
ax.set_xscale("log")
ax.set_xlim(5e-4, 1)
ax.set_ylim(0, 1)
ax.set_xlabel("Phase-test $p$-value")
ax.set_ylabel("Cumulative fraction")
ax.legend(loc="upper left", **style.LEGEND)
style.save(fig, "pvalues")
