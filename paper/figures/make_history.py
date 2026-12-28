"""Schematic of a possible history of an Ap star that began in a quadruple system. No data; not to scale. Writes history.pdf."""

import matplotlib.pyplot as plt
import numpy as np
import style
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch

AP, ALT, PAIR = style.PALETTE[0], style.PALETTE[5], style.PALETTE[1]
rng = np.random.default_rng(3)


def orbit(ax, c, a, e=0.0, tilt=0.0, squash=0.55, **kw):
    """Draw an ellipse with one focus at c; return a function that gives the point at eccentric anomaly E."""
    b, t = a * np.sqrt(1 - e * e) * squash, np.radians(tilt)

    def at(E):
        x, y = a * (np.cos(E) - e), b * np.sin(E)
        return c[0] + x * np.cos(t) - y * np.sin(t), c[1] + x * np.sin(t) + y * np.cos(t)

    s = np.linspace(0, 2 * np.pi, 300)
    ax.plot(*at(s), **{"color": style.MUTED, "lw": 0.6, "zorder": 1, **kw})
    return at


def star(ax, p, r, color, **kw):
    ax.add_patch(Circle(p, r, facecolor=color, edgecolor="white", lw=0.4, **{"zorder": 5, **kw}))


def pair(ax, c, a, r, colors, e=0.0, tilt=20.0, phase=0.6):
    """Two stars on opposite sides of their center of mass, each on its own orbit."""
    p = orbit(ax, c, a, e, tilt)
    q = orbit(ax, c, a, e, tilt + 180)
    star(ax, p(phase), r[0], colors[0])
    star(ax, q(phase), r[1], colors[1])


def field(ax, c, r, tilt=20.0):
    """Dipole field lines outside a star of radius r."""
    t = np.radians(tilt)
    for L in (1.9, 2.6):
        lim = np.arcsin(np.sqrt(1 / L))
        th = np.linspace(lim, np.pi - lim, 80)
        for s in (-1, 1):
            x, y = s * r * L * np.sin(th) ** 3, r * L * np.sin(th) ** 2 * np.cos(th)
            ax.plot(c[0] + x * np.cos(t) - y * np.sin(t), c[1] + x * np.sin(t) + y * np.cos(t), color=style.FIELD, lw=1.0, zorder=4)


def note(ax, x, y, s, **kw):
    ax.text(x, y, s, **{"fontsize": style.LABEL_SIZE, "ha": "center", "va": "center", "zorder": 9, **kw})


def arrow(ax, a, b, **kw):
    ax.add_patch(FancyArrowPatch(a, b, **{"arrowstyle": "-|>", "mutation_scale": 6, "lw": 0.7, "color": style.INK, "shrinkA": 0, "shrinkB": 0, "zorder": 8, **kw}))


def main():
    style.apply()
    fig, axs = plt.subplots(1, 5, figsize=(style.PAGE, 0.35 * style.PAGE))
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0.13, wspace=0.04)
    titles = ["(a) Two close pairs", "(b) Mutual torques", "(c) One pair merges", "(d) Product settles", "(e) Ap star and pair"]
    texts = ["four stars born in a\n2+2 hierarchy with\ntilted orbits", "inner orbits tilt and\nstretch in cycles; stars\npass ever closer",
             "gas is thrown off; shear\namplifies the magnetic\nfield", "the swollen star\ncontracts and its\nrotation slows",
             "3.2 $M_\\odot$ star with\n1.0 + 1.0 $M_\\odot$ dwarfs,\nas in HIP 2418"]
    times = ["birth", "cycles of ~$10^2$ yr", "days to years", "~$10^6$ yr", "today"]
    c0 = (0.0, 0.12)
    out = [np.radians(d) for d in (205, 25)]
    for ax, title, text in zip(axs, titles, texts, strict=True):
        ax.set(xlim=(-1.3, 1.3), ylim=(-1.95, 1.4), xticks=[], yticks=[], aspect="equal")
        ax.minorticks_off()
        ax.text(0, 1.27, title, fontsize=style.LABEL_SIZE + 0.5, ha="center", va="top", weight="bold", zorder=10)
        note(ax, 0, -1.42, text)
        at = orbit(ax, c0, 0.86, 0, 0, 0.8, ls=(0, (4, 3)))
    L, R = at(out[0]), at(out[1])
    small = (0.085, 0.085)

    def dwarfs(ax, a=0.21, **kw):
        pair(ax, R, a, small, (PAIR, PAIR), **{"tilt": 60, **kw})

    pair(axs[0], L, 0.27, (0.15, 0.13), (AP, ALT), tilt=-15)
    dwarfs(axs[0])

    ax = axs[1]
    for tilt, alpha in ((-35, 0.35), (0, 0.65)):
        orbit(ax, L, 0.27, 0.45, tilt, alpha=alpha)
    pair(ax, L, 0.25, (0.15, 0.13), (AP, ALT), e=0.55, tilt=38, phase=2.0)
    dwarfs(ax, e=0.3, tilt=85)
    arrow(ax, (L[0] + 0.32, L[1] + 0.48), (R[0] - 0.36, R[1] + 0.1), connectionstyle="arc3,rad=-0.25", arrowstyle="<|-|>")

    ax = axs[2]
    th, rad = rng.uniform(0, 2 * np.pi, 260), 0.22 + 0.28 * rng.random(260) ** 1.6
    ax.scatter(L[0] + rad * np.cos(th), L[1] + 0.8 * rad * np.sin(th), s=1.5, color=style.PALETTE[4], lw=0, zorder=3)
    star(ax, (L[0] - 0.08, L[1] - 0.02), 0.16, AP)
    star(ax, (L[0] + 0.10, L[1] + 0.03), 0.14, ALT)
    dwarfs(ax)

    ax = axs[3]
    for r, a in ((0.42, 0.18), (0.34, 0.25), (0.26, 0.4)):
        ax.add_patch(Circle(L, r, facecolor=ALT, alpha=a, lw=0, zorder=2))
    star(ax, L, 0.17, AP)
    field(ax, L, 0.17)
    p = [(L[0] + 0.55 * np.cos(np.radians(d)), L[1] + 0.55 * np.sin(np.radians(d))) for d in (60, 130)]
    arrow(ax, *p, connectionstyle="arc3,rad=0.3")
    dwarfs(ax)

    ax = axs[4]
    star(ax, L, 0.17, AP)
    for dx, dy, w in ((-0.35, 0.25, 0.6), (0.35, -0.3, 0.5)):
        ax.add_patch(Ellipse((L[0] + dx * 0.17, L[1] + dy * 0.17), w * 0.17, 0.12 * w, angle=20, color=style.INK, lw=0, zorder=6))
    field(ax, L, 0.17)
    dwarfs(ax)

    bar = fig.add_axes((0, 0, 1, 0.11), xlim=(0, 5), ylim=(0, 1))
    bar.axis("off")
    arrow(bar, (0.05, 0.8), (4.97, 0.8), lw=0.9)
    for i, t in enumerate(times):
        bar.plot(i + 0.5, 0.8, "o", color=style.INK, ms=3)
        note(bar, i + 0.5, 0.28, t.replace("~", r"$\sim$"))
    style.save(fig, "history")


if __name__ == "__main__":
    main()
