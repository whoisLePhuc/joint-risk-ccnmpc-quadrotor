<div align="center">

# Harmonic Obstacle Prediction and Committed Guidance for Chance-Constrained Quadrotor NMPC among Moving Obstacles

Code, experiments, and data of the paper.

[![CI](https://github.com/Hunggh06/joint-risk-ccnmpc-quadrotor/actions/workflows/ci.yml/badge.svg)](https://github.com/Hunggh06/joint-risk-ccnmpc-quadrotor/actions/workflows/ci.yml)
[![C99](https://img.shields.io/badge/C-C99%20Zero--Dependency-00599C.svg)](#installation)
[![MuJoCo](https://img.shields.io/badge/physics-MuJoCo%20Crazyflie%202-6f42c1.svg)](#quick-start)
[![Python](https://img.shields.io/badge/python-3.10%2B-3776AB.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

<img src="assets/readme/paper_scene.png" width="840" alt="Simulated corridor with fixed and moving obstacles and the flown path, and the Crazyflie 2 model with its body frame.">

[Paper (PDF)](paper/Harmonic-Obstacle-Prediction-and-Committed-Guidance-for-Chance-Constrained-Quadrotor-NMPC-among-Moving-Obstacles/tex/main.pdf) · [Architecture](#architecture) · [Formulation](#formulation) · [Results](#results) · [Quick start](#quick-start) · [Limitations](#limitations) · [Citation](#citation)

</div>

## Overview

A quadrotor that flies through a narrow corridor with moving obstacles must limit its collision risk without coming to a halt. This repository contains a controller for this task in C99 without dependencies (`ccmpc_c/`), a MuJoCo simulation of the Crazyflie 2 (`simulation/`), and the paper with all its experiments (`paper/`). The controller joins:

- **harmonic obstacle prediction**: extended Kalman filters that learn the frequency and centre of oscillating obstacles;
- **committed guidance**: a planner that keeps one side of an obstacle for a fixed time and changes it if the vehicle has not advanced;
- **chance-constrained NMPC** with equal shares of a joint risk budget;
- **a sliding-mode correction** of the command;
- **a safety filter** that tests the sum of the predicted risks.

The single techniques are known. New are their combination in one real-time controller and the evidence on what each part contributes.

## Architecture

```mermaid
flowchart LR
    Plant["Quadrotor and obstacles<br/>(MuJoCo, Crazyflie 2)"] --> ESKF["Error-state KF<br/>of the vehicle"]
    Plant --> EKF["Harmonic EKF<br/>per obstacle axis"]
    ESKF --> Pred["Means and covariances<br/>20 stages, 10 obstacles"]
    EKF --> Pred
    Pred --> Guide["Guidance planner<br/>with commitment"]
    Pred --> NMPC["Chance-constrained NMPC<br/>equal risk shares"]
    Guide -->|target| NMPC
    NMPC --> SMC["Sliding-mode<br/>correction"]
    SMC --> Filter["Safety filter<br/>sum test"]
    Filter -->|command accepted| Plant
    Filter -->|nothing passes| Em["Emergency step"]
    Em --> Plant
```

The loop runs every 50 ms.

## Formulation

### 1. Quadrotor Dynamics & Horizon

The 13-state quadrotor model $`x = [p^\top, v^\top, q^\top, \omega^\top]^\top \in \mathbb{R}^{13}`$ with control $`u = [\Delta T, \tau_x, \tau_y, \tau_z]^\top \in \mathcal{U}`$ evolves via:

```math
\begin{aligned}
\dot{p} &= v, & \dot{v} &= \frac{mg + \Delta T}{m} R(q) e_3 - g e_3 - d_{\mathrm{lin}} v, \\
\dot{q} &= \frac{1}{2}\Omega(\omega)q, & J\dot{\omega} &= \tau - \omega \times (J\omega) - D_{\mathrm{ang}}\omega
\end{aligned}
```

discretized with RK4 at $`\Delta t = 0.05\,\mathrm{s}`$ over horizon $`N = 20`$ ($`1.0\,\mathrm{s}`$).

### 2. Joint Chance Constraints & Inequality Augmented Lagrangian

For active obstacle slot $`s \in \{1, \dots, K\}`$ ($`K=10`$) at step $`k \in \{1, \dots, N\}`$ with yaw-aligned whitening matrix $`S_s`$, whitened separation $`y_{ks} = S_s(p_k - \hat{p}_{ks}^{\mathrm{obs}})`$, $`d_{w,ks} = \lVert y_{ks} \rVert_2`$, and unit normal $`n_{w,ks} = y_{ks} / d_{w,ks}`$, the linearized 1D collision probability is:

```math
p_{ks}(U) = \frac{1}{2}\mathrm{erfc}\left(\frac{d_{w,ks} - 1}{\sqrt{2}\,\sigma_{w,ks}}\right), \qquad \sigma_{w,ks} = \sqrt{(S_s n_{w,ks})^\top (P_{\mathrm{veh},k} + P_{\mathrm{obs},ks}) (S_s n_{w,ks})}
```

The union bound over all $`n = NK = 200`$ pairs limits the predicted joint risk of a horizon to $`\varepsilon = 0.10`$. The optimiser aims at equal shares,

```math
p_i(U) \le \varepsilon / n, \qquad i = 1, \dots, n,
```

with an augmented Lagrangian, spectral projected gradient steps, and adjoint gradients. The number of iterations is bounded, so this is a target and not a guarantee. A form that optimises the shares is also implemented (`OPT`); its derivation is in [TECHNICAL_REPORT.md](TECHNICAL_REPORT.md).

### 3. Safety filter

The filter simulates the corrected command, then the rest of the plan or one of six manoeuvres, and accepts it if the trajectory stays off the walls, keeps every predicted mean outside its ellipsoid, and passes the **sum test**

```math
\max_i p_i \le \bar\delta, \qquad \sum_i \max\{\underline\delta, p_i\} \le \varepsilon, \qquad \bar\delta = 0.005,\ \underline\delta = 10^{-4}.
```

This certifies the same bound as equal shares and rejects fewer plans. If nothing passes, the filter applies an emergency step, which has not passed the test.

### 4. Obstacle prediction and commitment

- **Harmonic EKF**, per axis: state $`[o, \dot o, c, \theta]^\top`$ with centre $`c`$ and squared frequency $`\theta \in [0, 16]`$, learned online. Mean and covariance are propagated over the horizon.
- **Commitment**: when no point of the guidance path is visible, the target lane is kept for 4 s. If the vehicle has advanced less than 0.5 m by then, the target moves to a lane at least 0.8 m away.

## Results

Paired simulations: for a given seed, all variants face the same obstacles and noise. The hypotheses were written before the runs ([protocol](paper/Harmonic-Obstacle-Prediction-and-Committed-Guidance-for-Chance-Constrained-Quadrotor-NMPC-among-Moving-Obstacles/experiments/PROTOCOL.md)). *On time* means arrival within 55 s on the fixed map (20 obstacles, 12 moving) and 60 s on random maps (14 obstacles).

| 600 flights per cell | Fixed map: on time | collision | Random maps: on time | collision |
|---|---:|---:|---:|---:|
| **Proposed controller** (equal shares, sum test, commitment) | **96.7 %** | 0.5 % | **79.2 %** | 0.2 % |
| Baseline (optimised shares, sum test, no commitment) | 90.2 % | 0.7 % | 64.8 % | 0.0 % |

- **Commitment** adds 10.0 points on the fixed map and 15.8 on random maps.
- **The sum test** adds 14.0 and 19.7 points over a test of equal shares.
- **Optimising the risk allocation** changes on-time arrivals by less than 5 points.

<p align="center">
<img src="assets/readme/paper_prediction.png" width="840" alt="Harmonic and constant-velocity prediction of one obstacle, and the error of both over the horizon.">
</p>

**Harmonic prediction.** One second ahead, the root-mean-square error on the fixed map is 0.15 m instead of 1.03 m with constant velocity. It lowers collisions there from 8.8 to 1.5 %. On random maps we found no significant effect.

<p align="center">
<img src="assets/readme/paper_blocks.png" width="480" alt="On-time arrivals and collisions of the full controller and of variants with one block removed or replaced.">
</p>

**Block study** (400 new seeds). The NMPC alone collides in 34.2 % of the flights on the fixed map, the full controller in 1.5 %. The safety filter showed no significant benefit at these sample sizes.

**Computing time.** 3.3 ms on average per control step on the fixed map and 1.5 ms on random maps (Intel Core i7-14700). On the fixed map 0.15 % of the steps took longer than 50 ms.

Results of an earlier benchmark of the solver are in [benchmarks/EARLIER_RESULTS.md](benchmarks/EARLIER_RESULTS.md).

## Installation

### 1. Build the controller

- **Linux / macOS (`Makefile` or `CMake`):**
  ```bash
  cd ccmpc_c
  make -j
  # Or via CMake:
  cmake -B build -DCMAKE_BUILD_TYPE=Release
  cmake --build build --config Release -j
  ```
- **Windows (`build.bat` or `CMake`):**
  ```bat
  cd ccmpc_c
  build.bat
  ```

### 2. Python and MuJoCo

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate   |   Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
# Or for exact original Windows benchmark package pins:
# pip install -r requirements-lock.txt && pip install -e . --no-deps
```

## Quick start

Build the library for the experiments and fly the proposed controller once:

```bash
cd paper/Harmonic-Obstacle-Prediction-and-Committed-Guidance-for-Chance-Constrained-Quadrotor-NMPC-among-Moving-Obstacles
python experiments/build_dll.py          # needs gcc or clang, or: pip install ziglang
python experiments/fly.py                # random map, seed 8008: arrives after 42.5 s
python experiments/fly.py --variant baseline   # same map and noise: still not there after 120 s
```

Times can differ slightly with another compiler.

Reproduce the paper (from the same folder; all seven experiments are 21,000 flights, about 2.5 h on 16 workers):

```bash
python experiments/configs.py d1,d2,d3,d4,d5,d6,d7 16
python experiments/analyse.py
python experiments/analyse_blocks.py
python experiments/tables.py
python experiments/figures.py
```

> [!IMPORTANT]
> The options of the paper are **off by default** in the C library and in the scripts of `ccmpc_c/`, so that earlier results stay reproducible. Use `fly.py`, or `Config(mode="UNI", filter="sum", guide_hold_s=4, guide_switch=True)` from `experiments/runner.py`.

Tests of the paper options, after the build above: `pytest ccmpc_c/tests/unit -v`.

## Limitations

- All results are simulations of one vehicle in one corridor; no hardware was used.
- The controller knows the shapes and identities of the obstacles and measures all of them in every step.
- The risk bound holds for one horizon under a Gaussian, linearised model. It is not the collision probability of a flight.
- On the fixed map nearly every flight with guidance arrives in the end, so the gains there are gains in time and depend on the time limit.
- No complete controller of another group was compared.

## Repository structure

```text
.
├── paper/                         # the paper: LaTeX source, experiments, protocol, raw results
├── ccmpc_c/                       # controller in C99: include/, src/, scripts/, tests/
├── simulation/                    # MuJoCo plant and utilities
├── models/bitcraze_crazyflie_2/   # Crazyflie 2 model (MIT licence)
├── perception_fov/, config/       # corridor, obstacles, scenario files
├── benchmarks/                    # earlier benchmark: data and EARLIER_RESULTS.md
├── TECHNICAL_REPORT.md            # derivations of the solver, including the optimised allocation
├── CHANGELOG.md, CITATION.cff, LICENSE
└── archive/                       # older data
```

## Citation

If you use this codebase or benchmark suite in your work, please cite [CITATION.cff](CITATION.cff):

```bibtex
@software{do2026jointriskccnmpc,
  author       = {Do, Viet Hung},
  title        = {Real-Time Joint Risk Allocation Chance-Constrained NMPC for Quadrotors},
  version      = {1.0.2},
  year         = {2026},
  url          = {https://github.com/Hunggh06/joint-risk-ccnmpc-quadrotor},
  license      = {MIT}
}
```
