"""Figures of the paper, drawn from paper/results/*.csv into paper/tex/fig_*.pdf."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from analyse import RES, wilson
from runner import ROOT

OUT = ROOT / "paper/tex"
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
# colour follows the mode in every figure; marker shape is the second channel
STY = {"OPT": ("#257de0", "o"), "UNI": ("#f47230", "s"), "IRA": ("#00b894", "^"), "DIRECT_N": ("#f2a600", "D"), "DIRECT": ("#ee7fac", "v")}
NAME = {"DIRECT_N": "DIRECT-N"}
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": 8, "axes.edgecolor": INK2, "axes.linewidth": 0.5,
                     "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.grid.axis": "y", "grid.color": GRID, "grid.linewidth": 0.5,
                     "axes.axisbelow": True, "pdf.fonttype": 42, "legend.frameon": False, "legend.fontsize": 7})


def rate(d, key, outcome):
    g = d[d.config == key]
    n, k = len(g), int((g.outcome == outcome).sum())
    assert n == 300, key
    lo, hi = wilson(k, n)
    return 100 * k / n, 100 * lo, 100 * hi


def lines(ax, d, xs, key, modes, outcome):
    for j, m in enumerate(modes):
        c, mk = STY[m]
        r = [rate(d, key(m, x), outcome) for x in xs]
        px = [i + 0.07 * (j - (len(modes) - 1) / 2) for i in range(len(xs))]
        ax.vlines(px, [q[1] for q in r], [q[2] for q in r], color=c, lw=0.7, alpha=0.7)
        ax.plot(px, [q[0] for q in r], color=c, lw=1.4, marker=mk, ms=4.6, mec="white", mew=0.7, label=NAME.get(m, m), solid_capstyle="round")
    ax.set_xticks(range(len(xs)), [f"{x:g}" for x in xs])
    ax.tick_params(length=2, width=0.5)


def eps_sweep():
    d = pd.read_csv(RES / "e1_eps_sweep.csv")
    eps = [0.01, 0.02, 0.05, 0.10, 0.20]
    fig, ax = plt.subplots(1, 2, figsize=(3.5, 1.75))
    for a, o in zip(ax, ("collision", "safe")):
        lines(a, d, eps, lambda m, e: f"{m}@{e:g}", list(STY), o)
        a.set_xlabel(r"risk budget $\varepsilon$")
        a.set_title(f"{o.capitalize()} flights (%)", fontsize=8, loc="left")
        a.set_ylim(0)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=5, loc="upper center", handlelength=1.4, columnspacing=0.9, handletextpad=0.35, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.92), pad=0.3, w_pad=0.8)
    fig.savefig(OUT / "fig_eps.pdf")


def weights():
    """Random maps (E7): both outcomes over the budget for three penalty weights."""
    d = pd.read_csv(RES / "e7_generality.csv")
    eps = (0.01, 0.02, 0.05, 0.10, 0.20)
    fig, ax = plt.subplots(2, 3, figsize=(3.5, 2.4), sharex=True, sharey="row")
    for j, w in enumerate(("0.1", "1", "10")):
        for i, o in enumerate(("safe", "collision")):
            lines(ax[i, j], d, eps, lambda m, e: f"w{w}/{m}@{e:g}", ("OPT", "UNI", "IRA") if w == "1" else ("OPT", "UNI"), o)
            ax[i, j].set_ylim(*((50, 100) if o == "safe" else (0, 30)))
        ax[0, j].set_title(rf"weight $\times${w}", fontsize=8, loc="left")
        ax[1, j].set_xticks(range(5), [".01", ".02", ".05", ".1", ".2"], fontsize=6.5)
    ax[0, 0].set_ylabel("safe (%)", labelpad=2); ax[1, 0].set_ylabel("collision (%)", labelpad=2)
    ax[1, 1].set_xlabel(r"risk budget $\varepsilon$")
    h, l = ax[0, 1].get_legend_handles_labels()
    fig.legend(h, l, ncol=3, loc="upper center", handlelength=1.6, bbox_to_anchor=(0.55, 1.01))
    fig.tight_layout(rect=(0, 0, 1, 0.94), pad=0.3, w_pad=0.6)
    fig.savefig(OUT / "fig_weights.pdf")


def sources():
    """E10/E11: difference to UNI at the original weight, averaged over the budgets, on random maps and on the fixed map."""
    from analyse import average
    d = pd.concat([pd.read_csv(RES / "e10_confounds.csv"), pd.read_csv(RES / "e11_long_uniform.csv"), pd.read_csv(RES / "e12_mechanism_weights.csv")])
    free, other = "#257de0", INK2
    rows = [("random", None, None), ("OPT", "OPT", free), ("DIRECT-N", "DIRECT_N", free), ("DIRECT", "DIRECT", free), ("IRA", "IRA", free), ("IRA-F", "IRA_full", free), ("UNI-S (short)", "UNI_short", other),
            ("UNI-L (long)", "UNI_long", other), ("fixed", None, None), ("IRA", "IRA", free), ("IRA-F", "IRA_full", free), ("UNI-S (short)", "UNI_short", other),
            ("fixed12", None, None), ("IRA-F", "IRA_full", free), ("UNI-S (short)", "UNI_short", other)]
    head = {"random": "Random maps", "fixed": "Fixed, 20 obst.", "fixed12": "Fixed, 12 obst."}
    fig, ax = plt.subplots(1, 2, figsize=(3.5, 2.5), sharey=True, gridspec_kw=dict(width_ratios=(1.5, 1)))
    for a, o in zip(ax, ("safe", "collision")):
        a.axvline(0, color=INK2, lw=0.7)
        for y, (name, mode, c) in enumerate(rows):
            if mode is None:
                sc = name
                continue
            m, lo, hi = average(d, f"{sc}/{mode}", f"{sc}/UNI", o, ("0.02", "0.05", "0.1") if sc == "random" else ("0.02", "0.1"))[:3]
            a.plot([lo, hi], [y, y], color=c, lw=1.2, solid_capstyle="round")
            a.plot(m, y, marker="o" if c == free else "s", color=c, ms=4.6, mec="white", mew=0.7)
        a.set_title(f"{o.capitalize()} (points)", fontsize=8, loc="left")
        a.grid(axis="y", visible=False); a.grid(axis="x", visible=True)
        a.tick_params(length=2, width=0.5); a.tick_params(axis="y", length=0)
        a.spines["left"].set_visible(False)
    ax[0].set_yticks(range(len(rows)), [head[n] if m is None else n for n, m, _ in rows])
    for t, (_, m, _) in zip(ax[0].get_yticklabels(), rows):
        t.set_color(INK); t.set_fontstyle("italic" if m is None else "normal")
    ax[0].invert_yaxis()
    fig.tight_layout(pad=0.3, w_pad=0.8)
    fig.savefig(OUT / "fig_sources.pdf")


def tuning():
    """E10/E12, random maps: both outcomes against the weight of the risk hinge, averaged over the budgets (same 300 seeds everywhere)."""
    import numpy as np
    d = pd.concat([pd.read_csv(RES / "e10_confounds.csv"), pd.read_csv(RES / "e12_mechanism_weights.csv")])
    xs, r = ("0.01", "0.03", "0.1", "1"), np.random.default_rng(0)
    fig, ax = plt.subplots(1, 2, figsize=(3.5, 1.75))
    for a, o in zip(ax, ("safe", "collision")):
        m = d.assign(v=d.outcome == o).pivot(index="seed", columns="config", values="v").astype(float)
        for j, mode in enumerate(("OPT", "UNI", "DIRECT_N", "DIRECT")):
            px, y = [], []
            for i, w in enumerate(xs):
                k = f"random/{mode}" + ("" if w == "1" else f"_w{w}")
                if f"{k}@0.02" in m:
                    v = 100 * m[[f"{k}@{e}" for e in ("0.02", "0.05", "0.1")]].mean(axis=1).to_numpy()
                    px.append(i + 0.08 * (j - 1.5)); y.append((v.mean(), *np.percentile(v[r.integers(0, 300, (4000, 300))].mean(1), [2.5, 97.5])))
            c, mk = STY[mode]
            a.vlines(px, [q[1] for q in y], [q[2] for q in y], color=c, lw=0.7, alpha=0.7)
            a.plot(px, [q[0] for q in y], color=c, lw=1.4, marker=mk, ms=4.6, mec="white", mew=0.7, label=NAME.get(mode, mode))
        a.set_xticks(range(4), xs); a.set_xlabel("weight relative to the original"); a.tick_params(length=2, width=0.5)
        a.set_title(f"{o.capitalize()} flights (%)", fontsize=8, loc="left")
    ax[0].set_ylim(65, 90); ax[1].set_ylim(0)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=4, loc="upper center", handlelength=1.6, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.92), pad=0.3, w_pad=0.8)
    fig.savefig(OUT / "fig_tuning.pdf")


def example():
    """Rendering and top views of the flights written by example_flight.py."""
    import ctypes
    import math

    import matplotlib.image as mi
    import numpy as np
    from matplotlib.patches import Rectangle
    from matplotlib.transforms import Affine2D
    from runner import N_OBS, _obs_pos, lib, ptr, set_scene
    d = pd.read_csv(RES / "example_flight.csv")
    set_scene("narrow", 20)
    size, yaw, b, goal = np.zeros((N_OBS, 3)), np.zeros(N_OBS), np.zeros(6), np.zeros(7)
    lib().ccmpc_get_obs_specs(ptr(size), ptr(yaw)); lib().ccmpc_get_corridor(ptr(b)); lib().ccmpc_get_goal(ptr(goal))
    pr, dyn = (ctypes.c_int * N_OBS)(), (ctypes.c_int * N_OBS)()
    lib().ccmpc_get_obs_present(pr, dyn)
    P = np.array([_obs_pos(t) for t in np.arange(0, 20, 0.05)])
    fig = plt.figure(figsize=(7.16, 2.0))
    g = fig.add_gridspec(3, 2, width_ratios=[1, 2.72], wspace=0.135, hspace=0.62, left=0.005, right=0.995, top=0.91, bottom=0.15)
    a = fig.add_subplot(g[:, 0]); a.imshow(mi.imread(OUT / "fig_scene.png")); a.axis("off")
    a.set_title(f"(a) IRA flight at $t$ = 17 s", fontsize=8, loc="left")
    for j, m in enumerate(("OPT", "UNI", "IRA")):
        a = fig.add_subplot(g[j, 1]); q = d[d["mode"] == m]
        for i in range(N_OBS):
            lo, hi, mid = P[:, i].min(0), P[:, i].max(0), P[:, i].mean(0)
            l, w = size[i, :2]
            if hi[0] - lo[0] > 0.05:      # sweep of the obstacles that move sideways
                a.add_patch(Rectangle((lo[1] - w / 2, -hi[0] - l / 2), w, hi[0] - lo[0] + l, fc="#6a4ce2", alpha=0.13, lw=0))
            c = P[0, i]                   # drawn at t = 0; plotted axes are (y, -x)
            r = Rectangle((c[1] - w / 2, -c[0] - l / 2), w, l, fc="#b8a6eb" if dyn[i] else "#6b7078", lw=0)
            r.set_transform(Affine2D().rotate_around(c[1], -c[0], yaw[i]) + a.transData)
            a.add_patch(r)
        a.plot(q.y, -q.x, color="white", lw=2.4, solid_capstyle="round")
        a.plot(q.y, -q.x, color=STY[m][0], lw=1.2, solid_capstyle="round")
        out, end = q.outcome.iloc[0], q.iloc[-1]
        mk = {"collision": ("X", 6), "timeout": ("s", 4.5), "safe": None}[out]
        if out != "safe":
            a.plot(end.y, -end.x, mk[0], ms=mk[1], color=INK, mec="white", mew=0.8, zorder=5, clip_on=False)
        a.plot(goal[1], -goal[0], "*", ms=6.5, color="#f2a600", mec=INK, mew=0.4, zorder=4)
        a.set_xlim(-1.5, 23.5); a.set_ylim(-b[1], -b[0]); a.set_aspect("auto"); a.grid(False)
        for sp in ("top", "right"):
            a.spines[sp].set_visible(True)
        a.set_yticks([-1, 0, 1], ["1", "0", "\u22121"]); a.tick_params(length=2, width=0.5)
        a.set_title(f"({'bcd'[j]}) {m}: {out} at {end.t + 0.05:.2f} s" if out != "timeout" else f"({'bcd'[j]}) {m}: timeout at 45 s", fontsize=8, loc="left", pad=2)
        if j == 1:
            a.set_ylabel("$x$ (m)", labelpad=1)
        if j < 2:
            a.set_xticklabels([])
    a.set_xlabel("$y$ (m)", labelpad=1)
    fig.savefig(OUT / "fig_example.pdf", dpi=300)


def theory():
    """Penalty charged for n = 2 risks (rho = 0, no caps): uniform, joint, and the benefit set between them."""
    import numpy as np
    from matplotlib.colors import LinearSegmentedColormap, LogNorm
    eps, n = 0.10, 2
    phi = lambda g: np.where(g <= 0, 0, np.where(g < 0.003, (42000 / 0.006 + 4.5e5) * g ** 2, 42000 * (g - 0.0015) + 4.5e5 * g ** 2))
    v = np.linspace(0, 0.15, 601); p, q = np.meshgrid(v, v); S = p + q
    uni = phi(p - eps / n) + phi(q - eps / n)
    e = np.maximum(S - eps, 0); lo = np.minimum(p, q)
    joint = np.where(lo >= e / 2, 2 * phi(e / 2), phi(lo) + phi(e - lo))       # Prop. 2
    assert np.all(joint <= uni + 1e-6)
    cm = LinearSegmentedColormap.from_list("b", ["#e3effc", "#257de0", "#0d3b73"]); cm.set_bad("white"); cm.set_under("white")
    fig, ax = plt.subplots(1, 2, figsize=(3.5, 1.85), sharey=True)
    for a, z, t in zip(ax, (uni, joint), ("(a) uniform", "(b) joint")):
        im = a.pcolormesh(v, v, np.ma.masked_less_equal(z, 1), cmap=cm, norm=LogNorm(100, 1.2e4), rasterized=True)
        a.plot([0, eps], [eps, 0], color=INK, lw=1)
        for f in (((eps / 2, eps, eps / 2), (0, 0, eps / 2)), ((0, 0, eps / 2), (eps / 2, eps, eps / 2))):
            a.fill(*f, fc="none", ec=INK, lw=0, hatch="/////" if z is uni else None)
            a.plot([*f[0], f[0][0]], [*f[1], f[1][0]], color=INK, lw=0.8)
        for x, y in ((0.066, 0.014), (0.014, 0.064)):
            a.text(x, y, r"$\mathcal{B}$", fontsize=9, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=0.8))
        a.set_title(t, fontsize=8, loc="left"); a.set_aspect("equal"); a.grid(False)
        a.set_xticks([0, 0.05, 0.1, 0.15], ["0", ".05", ".10", ".15"]); a.set_yticks([0, 0.05, 0.1, 0.15], ["0", ".05", ".10", ".15"])
        a.set_xlabel("$p_1$", labelpad=1); a.tick_params(length=2, width=0.5)
    ax[0].set_ylabel("$p_2$", labelpad=1)
    fig.subplots_adjust(left=0.1, right=0.86, top=0.9, bottom=0.17, wspace=0.12)
    c = fig.colorbar(im, cax=fig.add_axes([0.885, 0.2, 0.022, 0.66]), extend="max"); c.outline.set_visible(False); c.ax.tick_params(length=2, width=0.5)
    c.ax.set_title("penalty", fontsize=7, pad=6)
    fig.savefig(OUT / "fig_theory.pdf", dpi=300)


if __name__ == "__main__":
    eps_sweep()
    weights()
    sources()
    tuning()
    example()
    theory()
