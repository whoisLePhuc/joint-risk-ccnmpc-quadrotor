"""Tables of the paper as LaTeX rows, written from ../results into ../tex, so no number is copied by hand."""
import csv
import pathlib

import numpy as np
from analyse import coll, load, paired, within
from analyse_blocks import BLOCKS, LIM, primary

OUT = pathlib.Path(__file__).resolve().parents[1] / "tex"
NAME = {"full": "full controller", "no_ekf": "constant velocity", "no_smc": "no sliding mode", "no_filter": "no safety filter", "no_guide": "no guidance planner", "keep": "cost discount",
        "no_commit": "no commitment", "plain": "NMPC alone", "release": "allocation, no commitment"}


def num(x, d=1):
    s = f"{x:+.{d}f}"
    return "0." + "0" * d if float(s) == 0 else s


def ci(v):
    return f"${num(v[0])}$ $[{v[1] + 0:.1f},{v[2] + 0:.1f}]$".replace("-0.0", "0.0")


def pv(p):
    return "$<$0.001" if p < 0.001 else "1.00" if p > 0.995 else f"{p:.2f}" if p >= 0.1 else f"{p:.3f}"


def write(name, rows):
    (OUT / name).write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")


def rate3(R, lim):
    return [f"{100 * np.mean([f(r) for r in R]):.1f}" for f in (within(lim), within(1e9), coll)]


def main_table():
    """2 x 2 cells: filter test and commitment (D1 and D3, 600 seeds), and optimised allocation."""
    d = load("d1_main.csv")
    d.update(load("d3_share.csv"))
    rows = []
    for c, n in (("OPT_sum", "optimised & sum & no"), ("OPT_sum_G", "optimised & sum & yes"), ("UNI_share", "uniform & share & no"), ("UNI_share_G", "uniform & share & yes"), ("UNI_sum", "uniform & sum & no"), ("UNI_sum_G", r"\rowcolor{wash}\textbf{uniform} & \textbf{sum} & \textbf{yes}")):
        rows.append(" & ".join([n] + [q for sc in LIM for q in rate3(list(d[f"{sc}_{c}"].values()), LIM[sc])]) + r"\\")
    write("tab_main.tex", rows)


def blocks():
    d = load("d4_blocks.csv")
    pr = primary(d)
    rows = []
    for sc, t in (("fixed", "Fixed map"), ("random", "Random maps")):
        rows.append(rf"\multicolumn{{5}}{{@{{}}l}}{{\emph{{{t}}}}}\\")
        for h, o in BLOCKS:
            (a, p), (b, q) = pr["on time"][sc, h, o], pr["collision"][sc, h, o]
            rows.append(f"{NAME[o]} & {ci(a)} & {pv(p)} & {ci(b)} & {pv(q)}" + r"\\")
    write("tab_contrasts.tex", rows)


if __name__ == "__main__":
    main_table()
    blocks()
