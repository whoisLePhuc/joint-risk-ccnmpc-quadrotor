# Optimiser or Safety Filter? Locating the Benefit of Risk Allocation in Chance-Constrained NMPC for Quadrotor Flight

Separates the two places where risk allocation enters the v1.0.2 controller: the constraints of the optimiser and the acceptance test of the safety filter.

| Path | Content |
|---|---|
| `tex/` | paper source and `main.pdf` |
| `experiments/PROTOCOL.md` | hypotheses, sample sizes and reading rules, written before the runs; verdicts at the end |
| `experiments/configs.py` | experiments F1-F4: `python configs.py f1,f1x,f2,f3,f4 16` (about 14,400 flights, a few hours on 16 cores) |
| `experiments/analyse.py` | `python analyse.py f1`, `f2`, `f3`, `f4` |
| `experiments/{tables,figures,example_flight,check_theory}.py` | tables, figures, example flight, numerical check of the propositions |
| `results/` | one row per flight |
| `soft_penalty_study/` | archived first study on the older controller |

Build the controller first: `python experiments/build_dll.py` (from this folder). Tests of the added options: `pytest ccmpc_c/tests/unit`.
The options are off by default; the default outputs are bit-identical to v1.0.2.
