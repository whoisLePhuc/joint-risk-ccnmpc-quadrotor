"""Tables of the paper as LaTeX rows, written from ../results/*.csv into ../tex/tab_*.tex, so no number is copied by hand."""
import pathlib

import numpy as np
from analyse import COLL, EMERG, PRIMARY, RES, SAFE, holm, load, paired

OUT = pathlib.Path(__file__).resolve().parents[1] / "tex"
SCENES = (("fixed", "Fixed map"), ("random", "Random maps"))
ci = lambda v: f"${v['m']:+.1f}$ $[{v['lo']:.1f},{v['hi']:.1f}]$".replace("$+0.0$", "$0.0$").replace("$-0.0$", "$0.0$").replace("[-0.0", "[0.0").replace("-0.0]", "0.0]")  # noqa: E731
pv = lambda p: "$<$0.001" if p < 0.001 else "1" if p > 0.995 else f"{p:.2f}" if p >= 0.1 else f"{p:.3f}"  # noqa: E731


def primary(d):
    res = {f: {(sc, h): paired(d, f"{sc}_{a}", f"{sc}_{b}", f) for sc, _ in SCENES for h, a, b in PRIMARY} for f in (SAFE, COLL)}
    adj = dict(zip(res[SAFE], holm([v["p"] for v in res[SAFE].values()])))
    assert min(holm([v["p"] for v in res[COLL].values()])) > 0.995      # stated in the caption
    out = []
    for sc, title in SCENES:
        out.append(rf"\multicolumn{{4}}{{l}}{{\emph{{{title}}}}}\\")
        for h, a, b in PRIMARY:
            v = res[SAFE][sc, h]
            out.append(f"{h}: {a.replace('_', '/')} $-$ {b.replace('_', '/')} & {ci(v)} & {pv(adj[sc, h])} & {ci(res[COLL][sc, h])}" + r"\\")
    (OUT / "tab_primary.tex").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")


def plans(d):
    out = []
    for sc, title in SCENES:
        out.append(rf"\multicolumn{{6}}{{l}}{{\emph{{{title}}}}}\\")
        for c in ("OPT_sum", "UNI_share", "UNI_sum", "SUM_sum", "OPT_share"):
            R = list(d[f"{sc}_{c}"].values())
            q = lambda k: 100 * sum(int(r[k]) for r in R) / sum(int(r["ticks"]) for r in R)  # noqa: E731, B023
            out.append(f"{c.replace('_', '/')} & {100 * np.mean([SAFE(r) for r in R]):.1f} & {100 * np.mean([COLL(r) for r in R]):.1f} & {100 * np.mean([EMERG(r) for r in R]):.2f} & {q('plan_ok_sum'):.1f} & {q('plan_ok_share'):.1f}" + r"\\")
    (OUT / "tab_plans.tex").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    data = load("f1_factorial.csv", res=RES)
    primary(data)
    plans(data)
