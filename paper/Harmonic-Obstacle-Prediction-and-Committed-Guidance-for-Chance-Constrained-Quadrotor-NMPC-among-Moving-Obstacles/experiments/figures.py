"""Figures of the paper, drawn from ../results into ../tex/fig_*.pdf. Usage: python figures.py [names]"""
import csv
import pathlib
import sys

import numpy as np
from analyse import RES, coll, load, within
from analyse_blocks import LIM
from style import ACCENT, FIXED, INK, INK2, MOVING, OTHER, WASH, plt

OUT = pathlib.Path(__file__).resolve().parents[1] / "tex"


def wilson(v, z=1.959964):
    k, n = sum(v), len(v)
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * p, 100 * (c - h), 100 * (c + h)


def blocks():
    d = load("d4_blocks.csv")
    cells = [("full", "full controller"), ("keep", "cost discount"), ("no_commit", "no commitment"), ("no_guide", "no guidance"), ("no_ekf", "constant velocity"), ("no_smc", "no sliding mode"), ("no_filter", "no filter"), ("plain", "NMPC alone")]
    fig, ax = plt.subplots(1, 2, figsize=(3.5, 2.5), sharey=True, gridspec_kw={"width_ratios": [1.35, 1]})
    y = np.arange(len(cells))[::-1]
    for a, f_of in zip(ax, (within, lambda _: coll)):
        a.axhspan(len(cells) - 1.5, len(cells) - 0.5, color=WASH, zorder=0, lw=0)
        for sc, mk, off, lab in (("fixed", "o", 0.17, "fixed map"), ("random", "s", -0.17, "random maps")):      # scenes differ by the marker, not by colour
            for k, (c, _) in enumerate(cells):
                col = ACCENT if c == "full" else INK2
                m, lo, hi = wilson([f_of(LIM[sc])(q) for q in d[f"{sc}_{c}"].values()])
                a.hlines(y[k] + off, lo, hi, color=col, lw=0.9)
                a.plot(m, y[k] + off, mk, ms=4.2 if mk == "o" else 3.8, color=col, mfc=col if sc == "fixed" else "white", mew=0.9, clip_on=False)
            a.plot([], [], mk, ms=4.2 if mk == "o" else 3.8, color=INK2, mfc=INK2 if sc == "fixed" else "white", mew=0.9, label=lab)
        a.set_yticks(y, [n for _, n in cells])
        a.tick_params(axis="y", length=0)
        a.set_ylim(-0.5, len(cells) - 0.5)
    ax[0].get_yticklabels()[0].set_color(ACCENT)
    ax[0].set_xlabel("on time (%)", labelpad=2)
    ax[1].set_xlabel("collision (%)", labelpad=2)
    ax[0].set_xlim(right=100)
    ax[1].set_xlim(left=0)
    h, n = ax[1].get_legend_handles_labels()
    fig.legend(h, n, ncol=2, loc="upper center", bbox_to_anchor=(0.62, 1.02), handletextpad=0.2, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0, 1, 0.95), pad=0.3, w_pad=0.8)
    fig.savefig(OUT / "fig_blocks.pdf")


def example():
    """Top: both paths. Bottom: lane of the target over time while the vehicle without commitment is stuck."""
    from matplotlib.patches import Rectangle
    from matplotlib.transforms import Affine2D
    from runner import random_map
    rows = list(csv.DictReader(open(RES / "example_flight.csv", encoding="utf-8")))
    m = random_map(int(rows[0]["seed"]), 14)[:14]
    fig, ax = plt.subplots(3, 1, figsize=(3.5, 3.1), gridspec_kw={"height_ratios": [1, 1, 0.9]})
    for a, c, col, tag, name in zip(ax, ("random_release", "random_full"), (OTHER, ACCENT), "ab", ("without commitment", "with commitment")):
        q = [r for r in rows if r["cell"] == c]
        x, y = (np.array([float(r[k]) for r in q]) for k in "xy")
        for sl, sw, _, yaw, dyn, cx, cy, _, ax_, _, _, _, ph in m:      # plotted axes are (y, -x)
            if ax_ > 0:
                a.add_patch(Rectangle((cy - sw / 2, -cx - ax_ - sl / 2), sw, 2 * ax_ + sl, fc=MOVING, alpha=0.16, lw=0))
            b = Rectangle((cy - sw / 2, -(cx + ax_ * np.sin(ph)) - sl / 2), sw, sl, fc=MOVING if dyn else FIXED, lw=0)
            b.set_transform(Affine2D().rotate_around(cy, -(cx + ax_ * np.sin(ph)), yaw) + a.transData)
            a.add_patch(b)
        a.plot(y, -x, color="white", lw=2.2)
        a.plot(y, -x, color=col, lw=1.1)
        a.plot(y[100::100], -x[100::100], "o", ms=2.6, color=col, mec="white", mew=0.45, zorder=3)      # every 5 s
        if q[0]["outcome"] == "timeout":
            a.plot(y[-1], -x[-1], "s", ms=4.5, color=OTHER, mec=INK, mew=0.7, zorder=5)
        a.plot(22.0, 0, "*", ms=6.5, color=INK, mec="white", mew=0.4, zorder=4)
        a.set_xlim(-1.5, 23); a.set_ylim(-1.62, 1.62); a.grid(False)
        a.set_yticks([-1, 0, 1], ["1", "0", "\u22121"])
        end = "not arrived after 120 s" if q[0]["outcome"] == "timeout" else f"arrives at {float(q[-1]['t']) + 0.05:.1f} s"
        a.set_title(f"({tag}) {name}: {end}", loc="left", pad=2)
        a.set_ylabel("$x$ (m)", labelpad=1)
    ax[1].set_xlabel("$y$ (m)", labelpad=0)
    q = [r for r in rows if r["cell"] == "random_release" and float(r["t"]) >= 90]
    ax[2].plot([float(r["t"]) for r in q], [-float(r["guide_x"]) for r in q], color=OTHER, lw=1.0)
    ax[2].set_yticks([-1, 0, 1], ["1", "0", "\u22121"]); ax[2].set_ylim(-1.3, 1.3)
    ax[2].set_xlim(90, 120)
    ax[2].set_title("(c) lateral position of the target in (a), last 30 s", loc="left", pad=2)
    ax[2].set_xlabel("time (s)", labelpad=1); ax[2].set_ylabel("$x$ (m)", labelpad=1)
    from matplotlib.lines import Line2D
    key = [Rectangle((0, 0), 1, 1, fc=FIXED), Rectangle((0, 0), 1, 1, fc=MOVING), Rectangle((0, 0), 1, 1, fc=MOVING, alpha=0.16), Line2D([], [], marker="*", ls="", color=INK, ms=6)]
    fig.legend(key, ["fixed obstacle", "moving obstacle", "its sweep", "goal"], ncol=4, loc="upper center", bbox_to_anchor=(0.54, 1.01), handlelength=1.0, handleheight=0.8, handletextpad=0.4, columnspacing=1.1)
    fig.tight_layout(rect=(0, 0, 1, 0.94), pad=0.3, h_pad=0.5)
    fig.savefig(OUT / "fig_example.pdf")


def prediction():
    """(a), (b): predictions made every 1.5 s for one obstacle; (c): error over the horizon."""
    ex = list(csv.DictReader(open(RES / "prediction_example.csv", encoding="utf-8")))
    er = list(csv.DictReader(open(RES / "prediction_error.csv", encoding="utf-8")))
    fig, ax = plt.subplots(1, 3, figsize=(7.1, 2.0), gridspec_kw={"width_ratios": [1.25, 1.25, 1]})
    t0, t1 = 8.0, 14.0
    for a, mo, title in zip(ax, ("sine", "stopgo"), ("(a) oscillating obstacle", "(b) obstacle that stops and goes")):
        q = [r for r in ex if r["motion"] == mo]
        now = [r for r in q if r["ahead"] == "0" and t0 <= float(r["t"]) <= t1]
        tt = np.array([float(r["t"]) for r in now])
        a.plot(tt, [float(r["measured"]) for r in now], "o", ms=1.7, color=INK2, alpha=0.7, mew=0, label="measurement")
        a.plot(tt, [float(r["truth"]) for r in now], color=MOVING, lw=2.0, alpha=0.75, label="true position", solid_capstyle="round")
        first = True
        for s in range(int(t0 / 0.05) + 6, int((t1 - 1.0) / 0.05) + 1, 28):
            w = [r for r in q if int(r["step"]) == s]
            u = np.array([float(r["t"]) for r in w]) + np.arange(len(w)) * 0.05
            h, sd, c = (np.array([float(r[k]) for r in w]) for k in ("harmonic", "harmonic_std", "cv"))
            a.fill_between(u, h - 2 * sd, h + 2 * sd, color=ACCENT, alpha=0.16, lw=0)
            a.plot(u, c, color=OTHER, lw=1.1, ls=(0, (3, 1.2)), label="constant velocity" if first else None)
            a.plot(u, h, color=ACCENT, lw=1.2, label="harmonic, $\\pm2$ st. dev." if first else None)
            a.plot(u[0], h[0], "o", ms=3, color=ACCENT, mec="white", mew=0.4, zorder=5)
            first = False
        v = np.array([float(r["truth"]) for r in now]); m = np.ptp(v)
        a.set_ylim(v.min() - 0.75 * m, v.max() + 0.75 * m)
        a.set_xlim(t0, t1)
        a.set_title(title, loc="left", pad=3)
        a.set_xlabel("time (s)", labelpad=1)
        a.grid(False)
    ax[0].set_ylabel("lateral position (m)", labelpad=2)
    for mo, ls, n in (("sine", "-", "oscillating"), ("stopgo", (0, (1, 1)), "stop and go")):
        for model, col in (("constant velocity", OTHER), ("harmonic", ACCENT)):
            w = [r for r in er if r["motion"] == mo and r["model"] == model]
            ax[2].plot([float(r["ahead_s"]) for r in w], [float(r["rmse_m"]) for r in w], color=col, ls=ls, lw=1.3)
        ax[2].plot([], [], color=INK2, ls=ls, lw=1.3, label=n)
    ax[2].legend(loc="upper left", handlelength=1.8, borderaxespad=0.2)
    ax[2].set_xlim(0, 1); ax[2].set_ylim(0, None); ax[2].grid(axis="y")
    ax[2].set_title("(c) error of the prediction", loc="left", pad=3)
    ax[2].set_xlabel("time ahead (s)", labelpad=1); ax[2].set_ylabel("rms error (m)", labelpad=2)
    h, n = ax[0].get_legend_handles_labels()
    fig.legend(h, n, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.02), columnspacing=1.6, handlelength=1.8, markerscale=1.8)
    fig.tight_layout(rect=(0, 0, 1, 0.9), pad=0.3, w_pad=0.9)
    fig.savefig(OUT / "fig_prediction.pdf")


def arrival():
    """Share of the flights that have arrived, over the flight time."""
    d = load("d4_blocks.csv")
    fig, ax = plt.subplots(1, 2, figsize=(3.5, 1.85), sharey=True)
    for a, (sc, lim), n in zip(ax, LIM.items(), ("(a) fixed map", "(b) random maps")):
        a.axvline(lim, color=INK2, lw=0.6, ls=(0, (2, 2)))
        for c, col, ls, lab in (("no_guide", INK2, "-", "no guidance"), ("release", OTHER, "-", "baseline"), ("full", ACCENT, "-", "proposed")):
            r = list(d[f"{sc}_{c}"].values())
            t = np.sort([float(q["t_end_s"]) for q in r if q["outcome"] == "safe"])
            a.step(np.r_[0, t, 2 * lim], np.r_[0, np.arange(1, len(t) + 1), len(t)] / len(r) * 100, where="post", color=col, lw=1.3, ls=ls, label=lab)
        a.set_xlim(0, 2 * lim); a.set_ylim(0, 100); a.set_yticks([0, 25, 50, 75, 100]); a.set_xticks([0, 30, 60, 90] + ([120] if lim == 60 else []))
        a.grid(axis="y"); a.grid(axis="x", visible=False)
        a.set_title(n, loc="left", pad=3); a.set_xlabel("flight time (s)", labelpad=1)
    ax[0].set_ylabel("arrived (%)", labelpad=2)
    h, n = ax[0].get_legend_handles_labels()
    fig.legend(h[::-1], n[::-1], ncol=3, loc="upper center", bbox_to_anchor=(0.54, 1.03), columnspacing=1.2, handlelength=1.4)
    fig.tight_layout(rect=(0, 0, 1, 0.9), pad=0.3, w_pad=0.8)
    fig.savefig(OUT / "fig_arrival.pdf")


if __name__ == "__main__":
    for name in sys.argv[1:] or ("blocks", "example", "prediction", "arrival"):
        globals()[name]()
