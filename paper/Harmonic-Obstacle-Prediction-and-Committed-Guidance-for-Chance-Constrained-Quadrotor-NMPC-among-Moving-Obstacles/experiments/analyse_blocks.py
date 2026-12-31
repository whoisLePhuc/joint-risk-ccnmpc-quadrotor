"""Analysis of D4 to D7 by the rules of PROTOCOL.md. Usage: python analyse_blocks.py [results dir]"""
from analyse import RES, coll, holm, load, paired, rates, show, within

LIM = {"fixed": 55.0, "random": 60.0}
BLOCKS = [("B1", "no_ekf"), ("B2", "no_smc"), ("B3", "no_filter"), ("B4", "no_guide"), ("B5", "keep")]
SECOND = ["no_commit", "plain", "release"]


def contrasts(d, others, f_of):
    return {(sc, h, o): paired(d, f"{sc}_full", f"{sc}_{o}", f_of(LIM[sc])) for sc in LIM for h, o in others}


def primary(d, others=BLOCKS):
    """{outcome: {(scene, id, cell): (contrast, Holm p)}}"""
    out = {}
    for name, f in (("on time", within), ("collision", lambda _: coll)):
        r = contrasts(d, others, f)
        out[name] = {k: (v, p) for (k, v), p in zip(r.items(), holm([v[5] for v in r.values()]))}
    return out



def backup(d):
    r = {(n, sc, c): paired(d, f"{sc}_{c}", f"{sc}_{c}_no_filter", f(LIM[sc])) for n, f in (("collision", lambda _: coll), ("on time", within)) for sc in LIM for c in ("no_ekf", "no_guide")}
    return {k: (v, p) for (k, v), p in zip(r.items(), holm([v[5] for v in r.values()]))}


D7 = [("H1", "full", "hold_only"), ("H2", "hold_only", "no_commit"), ("H3", "no_smc", "no_smc_no_commit"), ("--", "hold_only", "keep")]


def rule(d, f_of, pairs=D7[:3]):
    return {(sc, h, a, b): paired(d, f"{sc}_{a}", f"{sc}_{b}", f_of(LIM[sc])) for sc in LIM for h, a, b in pairs}


if __name__ == "__main__":
    d = load("d4_blocks.csv")
    for sc in LIM:
        rates(d, sc, LIM[sc])
    for name, r in primary(d).items():
        print("D4", name)
        for k, (v, p) in r.items():
            print("  ", *k, show(v, p))
    for name, f in (("on time", within), ("collision", lambda _: coll), ("final", lambda _: within(1e9))):
        print("D4 secondary", name)
        for k, v in contrasts(d, [("", o) for o in SECOND] + (BLOCKS if name == "final" else []), f).items():
            print("  ", *k, show(v))
    if (RES / "d5_stopgo.csv").exists():
        q = load("d5_stopgo.csv")
        for sc in LIM:
            rates(q, sc, LIM[sc])
        r = {(n, k): v for n, f in (("on time", within), ("collision", lambda _: coll)) for k, v in contrasts(q, BLOCKS[:1], f).items()}
        print("D5")
        for (k, v), p in zip(r.items(), holm([v[5] for v in r.values()])):
            print("  ", *k, show(v, p))
    if (RES / "d6_backup.csv").exists():
        d.update(load("d6_backup.csv"))
        q = {k: v for k, v in d.items() if "no_filter" in k}
        for sc in LIM:
            rates(q, sc, LIM[sc])
        print("D6, with minus without filter")
        for (k, (v, p)) in backup(d).items():
            print("  ", *k, show(v, p))
    if (RES / "d7_rule.csv").exists():
        q = load("d7_rule.csv")
        for sc in LIM:
            rates(q, sc, LIM[sc])
        d.update(q)
        r = rule(d, within)
        print("D7 on time")
        for (k, v), p in zip(r.items(), holm([v[5] for v in r.values()])):
            print("  ", *k, show(v, p))
        for name, f in (("on time", within), ("final", lambda _: within(1e9)), ("collision", lambda _: coll)):
            print("D7 secondary", name)
            for k, v in rule(d, f, D7[3:] if name == "on time" else D7).items():
                print("  ", *k, show(v))
