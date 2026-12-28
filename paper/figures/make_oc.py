"""Rotation timing of six stars against the DR4 orbit. Reads analysis/figdata.json; writes oc.pdf."""
import json

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
D = json.load(open(style.ROOT / "analysis/figdata.json"))
names = ["HD 63728", "J192135.14+440302.4", "HD 248784", "HD 213871", "J191430.53+402714.1", "HD 80485"]
fig, axes = plt.subplots(3, 2, figsize=(style.PAGE, 0.72 * style.PAGE))
for ax, n in zip(axes.flat, names, strict=False):
    d = D[n]
    ax.axhline(0, color=style.MUTED, lw=0.5)
    ax.plot(d["T"], d["m1"], color=style.PALETTE[0], label="Gaia DR4 orbit")
    ax.errorbar(d["t"], d["oc"], yerr=d["e"], fmt="o", color=style.INK, elinewidth=0.6, label="TESS rotation timing")
    y = np.r_[np.array(d["oc"]) - d["e"], np.array(d["oc"]) + d["e"], d["m1"]]
    y = y[np.abs(y) < (320 if n == "HD 63728" else 1000)]
    ax.set_ylim(y.min() * 1.15, y.max() * 1.5)
    ax.text(0.02, 0.95, f"{n.split('.')[0]}, $P_{{\\rm orb}}$ = {d['Porb']:.0f} d", transform=ax.transAxes, va="top", fontsize=style.LABEL_SIZE, bbox=style.LABEL_BOX)
axes[0, 1].legend(loc="upper right", **style.LEGEND)
for ax in axes[-1]:
    ax.set_xlabel("BJD $-$ 2457000 (d)")
for ax in axes[:, 0]:
    ax.set_ylabel("Delay (s)")
fig.tight_layout()
style.save(fig, "oc")
