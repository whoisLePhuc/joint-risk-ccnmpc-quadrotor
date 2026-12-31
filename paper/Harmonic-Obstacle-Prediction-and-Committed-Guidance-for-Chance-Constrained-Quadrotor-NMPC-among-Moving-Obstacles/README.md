# Harmonic Obstacle Prediction and Committed Guidance for Chance-Constrained Quadrotor NMPC among Moving Obstacles

The repository is the code of this paper. The controller: uniform risk shares in the optimiser, sum test in the filter, harmonic EKF, guidance planner with commitment.

| Path | Content |
|---|---|
| `tex/` | paper source and `main.pdf` |
| `tex_vi/` | Vietnamese version, with its own `main.pdf`; shares `refs.bib` and `style.tex` with `tex/` |
| `experiments/vietnamese.py` | figures and table rows of the Vietnamese version, same data and scripts |
| `experiments/PROTOCOL.md` | hypotheses and rules, written before the runs, with verdicts |
| `experiments/configs.py` | experiments D1-D7: `python configs.py d1,d2,d3,d4,d5,d6,d7 16` (21,000 flights, about 2.5 h on 16 workers) |
| `experiments/{analyse,analyse_blocks}.py` | contrasts of D1-D3 and D4-D7 |
| `experiments/sensitivity.py`, `smc_diagnostic.py` | other time limits; effect of the sliding-mode term on tracking and speed |
| `experiments/fly.py` | one flight of the proposed controller or a variant |
| `experiments/timing.py` | computing time; run it with nothing else |
| `experiments/{tables,figures,example_flight}.py` | tables, figures, example flight |
| `experiments/style.py`, `tex/style.tex` | colours and lines of all figures; each colour has one meaning, change both files together |
| `experiments/prediction.py` | accuracy of the two obstacle predictions; compares its copy of the filters with the controller library first |
| `experiments/render_scene.py` | 3D pictures of the scene and the vehicle (Crazyflie 2 model, MIT licence, `models/bitcraze_crazyflie_2/LICENSE`) |
| `experiments/pilot.py`, `results/pilot/` | tuning on seeds that are not reused |
| `results/` | one row per flight |
| `RELATED_WORK.md` | prior work on choosing and keeping a passage |

Build the controller first: `python experiments/build_dll.py` (from this folder). Tests: `pytest ccmpc_c/tests/unit`. New options are off by default.
The proposed controller is `Config(mode="UNI", filter="sum", guide_hold_s=4, guide_switch=True)`.
