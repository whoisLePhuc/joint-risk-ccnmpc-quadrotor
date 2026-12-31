"""E9: replication of the acceptance-test result (E5, H1) on new seeds, and allocation without the bounds on delta."""
from runner import ROOT, Config, run

CONFIGS = [Config("OPT", mode="OPT"), Config("OPT_V", mode="OPT", options=(("full_linesearch", 1),)),
           Config("OPT_V_free", mode="OPT", options=(("full_linesearch", 1), ("free_delta", 1))),
           Config("UNI", mode="UNI"), Config("DIRECT_N", mode="DIRECT_N")]

if __name__ == "__main__":
    run(CONFIGS, range(2600, 3200), ROOT / "paper/results/e9_replication.csv")
