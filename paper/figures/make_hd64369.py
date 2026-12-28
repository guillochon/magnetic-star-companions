"""HD 64369: timing and epoch astrometry with one orbit. Reads analysis/hd64369.json; writes hd64369.pdf."""
import json

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
d = {k: np.array(v) for k, v in json.load(open(style.ROOT / "analysis/hd64369.json")).items()}
fig, ax = plt.subplots(2, 1, figsize=(style.COLUMN, 1.25 * style.COLUMN))
ax[0].plot(d["T"], d["full"], color=style.PALETTE[0], label="joint orbit")
ax[0].errorbar(d["tt"], d["oc"], yerr=d["et"], fmt="o", color=style.INK, elinewidth=0.6, label="TESS timing")
ax[0].set_ylabel("Timing residual (s)")
ax[0].set_xlabel("BJD $-$ 2457000 (d)")
ax[0].set_xlim(1200, 4100)
ax[0].set_ylim(-330, 520)
ax[0].legend(loc="upper left", **style.LEGEND)
ax[1].axhline(0, color=style.MUTED, lw=0.5)
ax[1].errorbar(d["t"], d["r5"], yerr=d["ea"], fmt="s", mfc="white", color=style.PALETTE[1], elinewidth=0.6, label="single-star model")
ax[1].errorbar(d["t"], d["r"], yerr=d["ea"], fmt="o", color=style.INK, elinewidth=0.6, label="joint orbit")
ax[1].set_ylabel("Along-scan residual (mas)")
ax[1].set_xlabel("BJD $-$ 2457000 (d)")
ax[1].set_ylim(-0.55, 0.75)
ax[1].legend(loc="upper left", ncol=2, **style.LEGEND)
fig.tight_layout()
style.save(fig, "hd64369")
