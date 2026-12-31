"""Figures of the paper, drawn from ../results/*.csv into ../tex/fig_*.pdf. Usage: python figures.py [names]"""
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from analyse import COLL, RES, SAFE, load

OUT = pathlib.Path(__file__).resolve().parents[1] / "tex"
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
# colour follows the optimiser in every figure; marker shape is the second channel
STY = {"OPT": ("#257de0", "o"), "UNI": ("#f47230", "s"), "SUM": ("#00b894", "^")}
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": 8, "axes.edgecolor": INK2, "axes.linewidth": 0.5,
                     "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.grid.axis": "y", "grid.color": GRID, "grid.linewidth": 0.5,
                     "axes.axisbelow": True, "pdf.fonttype": 42, "legend.frameon": False, "legend.fontsize": 7})


def wilson(k, n, z=1.959964):
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * p, 100 * (c - h), 100 * (c + h)


def rate(d, key, f, last=10**9):
    v = [f(r) for s, r in d[key].items() if s < last]
    return wilson(sum(v), len(v))


def series(ax, d, keys, mode, f, off, last=10**9, ls="-"):
    c, mk = STY[mode]
    x = [i + off for i, k in enumerate(keys) if k in d]
    r = [rate(d, k, f, last) for k in keys if k in d]
    ax.vlines(x, [q[1] for q in r], [q[2] for q in r], color=c, lw=0.8, alpha=0.7)
    ax.plot(x, [q[0] for q in r], ls, color=c, lw=1.4, marker=mk, ms=4.8, mec="white", mew=0.7, label=mode)
    return x, [q[0] for q in r]


def factorial(res=RES):
    """Outcome against the acceptance test, one line per optimiser: slope = filter, gap = optimiser."""
    d = load("f1_factorial.csv", "f1_extra_cells.csv", res=res)
    fig, ax = plt.subplots(2, 2, figsize=(3.5, 2.75), sharex=True, sharey="row")
    tests = ("share", "sum", "off")
    for j, sc in enumerate(("fixed", "random")):
        for i, f in enumerate((SAFE, COLL)):
            for m, off in (("OPT", -0.09), ("UNI", 0.0), ("SUM", 0.09)):
                x, y = series(ax[i, j], d, [f"{sc}_{m}_{t}" for t in tests], m, f, off)
                rel = {"OPT": 1, "UNI": 0}.get(m)      # ring: released pairing
                if rel is not None:
                    ax[i, j].plot(x[rel], y[rel], "o", ms=9.5, mfc="none", mec=INK, mew=0.8, zorder=5, label="released" if m == "UNI" else None)
            ax[i, j].tick_params(length=2, width=0.5)
        ax[0, j].set_title(("Fixed map", "Random maps")[j], fontsize=8, loc="left")
        ax[1, j].set_xticks(range(3), ["share\ntest", "sum\ntest", "no\nfilter"])
        ax[1, j].set_xlim(-0.35, 2.35)
    ax[0, 0].set_ylabel("safe (%)", labelpad=2); ax[1, 0].set_ylabel("collision (%)", labelpad=2)
    ax[1, 0].set_ylim(0)
    h, l = ax[0, 0].get_legend_handles_labels()
    q = dict(zip(l, h))
    fig.legend([q[k] for k in ("OPT", "UNI", "SUM", "released")], ["OPT", "UNI", "SUM", "released pairing"], ncol=4, loc="upper center", handlelength=1.5, columnspacing=1.0, bbox_to_anchor=(0.54, 1.01))
    fig.tight_layout(rect=(0.025, 0, 1, 0.94), pad=0.3, w_pad=0.7)
    fig.savefig(OUT / "fig_factorial.pdf")


def grids(res=RES):
    """Budget and penalty sweeps on random maps, same 300 seeds everywhere."""
    d = load("f1_factorial.csv", "f2_budget.csv", "f3_penalty.csv", res=res)
    fig, ax = plt.subplots(2, 2, figsize=(3.5, 2.6), sharey="row", sharex="col")
    cols = ((r"budget $\varepsilon$", ["_eps0.02", "_eps0.05", ""], ["0.02", "0.05", "0.10"]), (r"AL penalty / released", ["_rho_scale0.1", "", "_rho_scale10.0"], ["0.1", "1", "10"]))
    for j, (lab, tags, ticks) in enumerate(cols):
        for i, f in enumerate((SAFE, COLL)):
            for m, off in (("OPT", -0.09), ("UNI", 0.0), ("SUM", 0.09)):
                series(ax[i, j], d, [f"random_{m}_sum{t}" for t in tags], m, f, off, last=5300)
            if j == 0:
                x = [q + 0.18 for q in range(3)]
                r = [rate(d, f"random_UNI_share{t}", f, 5300) for t in tags]
                ax[i, j].vlines(x, [q[1] for q in r], [q[2] for q in r], color=STY["UNI"][0], lw=0.8, alpha=0.7)
                ax[i, j].plot(x, [q[0] for q in r], "--", color=STY["UNI"][0], lw=1.2, marker="s", ms=4.6, mfc="white", mec=STY["UNI"][0], mew=1.0, label="UNI/share")
            ax[i, j].tick_params(length=2, width=0.5)
        ax[1, j].set_xticks(range(3), ticks); ax[1, j].set_xlabel(lab, labelpad=2)
    ax[0, 0].set_ylabel("safe (%)", labelpad=2); ax[1, 0].set_ylabel("collision (%)", labelpad=2)
    ax[1, 0].set_ylim(0)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, ["OPT/sum", "UNI/sum", "SUM/sum", "UNI/share"], ncol=4, loc="upper center", handlelength=1.7, columnspacing=0.9, handletextpad=0.4, bbox_to_anchor=(0.54, 1.01))
    fig.tight_layout(rect=(0.025, 0, 1, 0.94), pad=0.3, w_pad=0.7)
    fig.savefig(OUT / "fig_grids.pdf")


def theory():
    eps = 0.10
    fig, a = plt.subplots(figsize=(2.3, 1.95))
    a.fill([0, eps, 0], [0, 0, eps], fc="#cfe2f9", ec="none")
    a.fill([0, eps / 2, eps / 2, 0], [0, 0, eps / 2, eps / 2], fc="#f9cdb4", ec="none")
    a.plot([0, eps], [eps, 0], color="#257de0", lw=1.4)
    a.plot([0, eps / 2, eps / 2], [eps / 2, eps / 2, 0], color="#f47230", lw=1.4)
    a.text(0.025, 0.025, "both tests\naccept", ha="center", va="center", fontsize=7.5)
    for x, y in ((0.0665, 0.0145), (0.0165, 0.0635)):
        a.text(x, y, r"$\mathcal{B}$", ha="center", va="center", fontsize=10)
    a.annotate("sum test", (0.079, 0.021), (0.083, 0.047), fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
    a.annotate("share test", (0.042, 0.05), (0.052, 0.082), fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
    a.set_xlim(0, 0.115); a.set_ylim(0, 0.115); a.set_aspect("equal"); a.grid(False)
    a.set_xticks([0, 0.05, 0.1], ["0", r"$\varepsilon/2$", r"$\varepsilon$"]); a.set_yticks([0, 0.05, 0.1], ["0", r"$\varepsilon/2$", r"$\varepsilon$"])
    a.set_xlabel("$p_1$", labelpad=1); a.set_ylabel("$p_2$", labelpad=1); a.tick_params(length=2, width=0.5)
    fig.tight_layout(pad=0.3)
    fig.savefig(OUT / "fig_theory.pdf")


def example(res=RES):
    """Top views of the flights written by example_flight.py; dots mark emergency steps."""
    import csv
    from matplotlib.patches import Rectangle
    from matplotlib.transforms import Affine2D
    from runner import random_map
    rows = list(csv.DictReader(open(pathlib.Path(res) / "example_flight.csv", encoding="utf-8")))
    m = random_map(int(rows[0]["seed"]), 14)[:14]
    fig, ax = plt.subplots(3, 1, figsize=(3.5, 2.75), sharex=True, sharey=True)
    for a, c, tag in zip(ax, ("UNI_share", "UNI_sum", "OPT_sum"), "abc"):
        q = [r for r in rows if r["cell"] == c]
        x, y, e = (np.array([float(r[k]) for r in q]) for k in ("x", "y", "gate"))
        for size_l, size_w, _, yaw, dyn, cx, cy, _, ax_, _, _, _, ph in m:      # plotted axes are (y, -x)
            if ax_ > 0:
                a.add_patch(Rectangle((cy - size_w / 2, -cx - ax_ - size_l / 2), size_w, 2 * ax_ + size_l, fc="#6a4ce2", alpha=0.13, lw=0))
            b = Rectangle((cy - size_w / 2, -(cx + ax_ * np.sin(ph)) - size_l / 2), size_w, size_l, fc="#b8a6eb" if dyn else "#6b7078", lw=0)
            b.set_transform(Affine2D().rotate_around(cy, -(cx + ax_ * np.sin(ph)), yaw) + a.transData)
            a.add_patch(b)
        a.plot(y, -x, color="white", lw=2.4)
        a.plot(y, -x, color=STY[c[:3]][0], lw=1.2)
        a.plot(y[e == 3], -x[e == 3], ".", color=INK, ms=2.6, mec="none", zorder=4)
        if q[0]["outcome"] == "timeout":
            a.plot(y[-1], -x[-1], "s", ms=4.5, color=INK, mec="white", mew=0.8, zorder=5)
        a.plot(22.0, 0, "*", ms=6.5, color="#f2a600", mec=INK, mew=0.4, zorder=4)
        a.set_xlim(-1.5, 23); a.set_ylim(-1.62, 1.62); a.set_aspect("auto"); a.grid(False)
        for sp in ("top", "right"):
            a.spines[sp].set_visible(True)
        a.set_yticks([-1, 0, 1], ["1", "0", "\u22121"]); a.tick_params(length=2, width=0.5)
        end = "timeout" if q[0]["outcome"] == "timeout" else f"arrives at {float(q[-1]['t']) + 0.05:.1f} s"
        a.set_title(f"({tag}) {c.replace('_', '/')}: {end}, {int((e == 3).sum())} emergency step{'s' * (int((e == 3).sum()) != 1)}", fontsize=8, loc="left", pad=2)
    ax[1].set_ylabel("$x$ (m)", labelpad=1); ax[2].set_xlabel("$y$ (m)", labelpad=1)
    fig.tight_layout(pad=0.3, h_pad=0.5)
    fig.savefig(OUT / "fig_example.pdf")


if __name__ == "__main__":
    for name in sys.argv[1:] or ("factorial", "grids", "theory", "example"):
        globals()[name]()
