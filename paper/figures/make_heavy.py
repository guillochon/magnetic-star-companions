"""Timing and DR4 epoch velocities of the two best-measured heavy companions. Reads analysis/companions/figdata.json; writes heavy.pdf."""
import json

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
D = json.load(open(style.ROOT / "analysis/companions/figdata.json"))["heavy"]
fig, axs = plt.subplots(2, 2, figsize=(style.PAGE, 0.54 * style.PAGE), gridspec_kw=dict(hspace=0.5, wspace=0.22))
for (n, d), (a, b) in zip(D.items(), axs, strict=True):
    a.plot(np.array(d["g"]) + 7000, d["h"], color=style.PALETTE[0])
    a.errorbar(np.array(d["t"]) + 7000, d["oc"], yerr=d["s"], fmt="o", color=style.INK, elinewidth=0.7)
    a.set_xlabel("BJD $-$ 2,450,000 (d)")
    a.set_ylabel("Delay (s)")
    a.set_title(f"{n}: rotation timing")
    b.plot(d["p"], d["rv"], color=style.PALETTE[0])
    b.errorbar(d["ph"], d["v"], yerr=d["ev"], fmt="s", mfc="white", color=style.PALETTE[1], elinewidth=0.6)
    b.set_xlim(0, 1)
    b.set_xlabel("Orbital phase from periastron")
    b.set_ylabel(r"Relative velocity (km s$^{-1}$)")
    b.set_title(f"{n}: DR4 epoch velocities")
style.save(fig, "heavy")
