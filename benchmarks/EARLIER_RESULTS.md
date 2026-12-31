# Earlier benchmark: `OPTIMIZED` against `UNIFORM`

These results were obtained with the solver before the experiments of the [paper](../README.md). Text and data are kept as they were; the paper does not use them.

**How to read them.** The two strategies differ in two things at once. `OPTIMIZED` optimises the risk allocation *and* its safety filter tests the sum of the risks. `UNIFORM` uses equal shares *and* its filter tests every risk against its share. The paper separates the two: with the same sum test, both allocations arrive on time equally often within 5 points, and the filter test makes the difference (14 to 20 points). The advantage of `OPTIMIZED` below should therefore not be read as an effect of the allocation.

<p align="center">
<img src="../assets/readme/v100_narrow_demo.gif" width="760" alt="Real-time MuJoCo 3D closed-loop flight comparing Joint Risk OPTIMIZED (blue) vs UNIFORM (orange) in the Narrow Dense corridor under stochastic wind and sensor noise.">

<sub>Closed-loop MuJoCo Crazyflie 2 flight (Seed 402, Narrow Dense corridor, stochastic wind &sigma;<sub>wind</sub>
</p>

## Experimental Results

All benchmarks evaluate the **frozen `v1.0.0` algorithm** on the **Narrow Dense Corridor** (20 obstacles / 12 dynamic, $`\varepsilon = 0.10`$, `OPT d_max = 0.005`, real MuJoCo wind $`\sigma_{\mathrm{wind}} = 0.35\,\mathrm{m/s}^2`$, obstacle noise $`\sigma_{\mathrm{obs}} = 0.05\,\mathrm{m}`$, initial pose noise $`0.08\,\mathrm{m} / 5^\circ`$, identical paired noise per seed). `Rmax` and `CV_fin` are computed over **100% of ticks, including `INFEAS`**. All published CSVs are preserved untouched in [`benchmarks/published_v1.0.0/`](published_v1.0.0/) with SHA-256 checksums.

<p align="center">
<img src="../assets/readme/v100_traj_3d_comparison.png" width="840" alt="3D closed-loop trajectory comparison between OPTIMIZED and UNIFORM on Seed 402 in the Narrow Dense corridor.">
</p>

### 1. Pre-Registered Independent Verification (`N = 110` Unseen Seeds: `500–609`)

Sample size was pre-registered *a priori* via Connor's (1987) paired McNemar power analysis ($`\alpha = 0.05`$ two-sided, power `80%`, pilot discordant rates $`p_{10}=0.16,\; p_{01}=0.04 \Rightarrow N_{\mathrm{req}} = 106 \rightarrow N = 110`$). Source: [`prereg_110seeds_500_609_harmonic_al_psf015.csv`](published_v1.0.0/prereg_110seeds_500_609_harmonic_al_psf015.csv).

| Strategy | Safe-Reach (`95% Wilson CI`) | Collision (`95% CI`) | $d_{\min}$ [m] | $t_{\text{reach}}$ [s] (all reached) | `Rmax` (mean / P95) | `CV_fin` | PSF `Pass` / **`INFEAS`** | `KKT_max` |
|---|---|---|---:|---:|---:|---:|---|---:|
| **`OPTIMIZED`** | **103/110 (93.6%, [87.4, 96.9]%)** | **1/110 (0.9%, [0.2, 5.0]%)** | `0.222 ± 0.066` | **`45.85 ± 3.98`** (`n=104`) | `0.277 / 1.711` | `0.00043` | **98.64%** / **`0.68%`** (`822/121,110`) | `5.28e-12` |
| **`UNIFORM`** | 95/110 (86.4%, [78.7, 91.6]%) | 2/110 (1.8%, [0.5, 6.4]%) | `0.224 ± 0.067` | `48.07 ± 3.28` (`n=97`) | `0.204 / 1.544` | `0.00041` | 93.80% / **`2.85%`** (`3,448/121,110`) | — |

- **Paired Tests (`N = 110`):**
  - **PSF Infeasibility (`INFEAS`):** `OPTIMIZED` reduces infeasible ticks by **4.2×** (`0.68%` vs. `2.85%`, `-23.9 ticks/ep`, **Wilcoxon $p = 9.29 \times 10^{-19}$**).
  - **Completion Time (`t_reach`):** Computed across the **`n = 92` paired seeds where both modes have valid finite arrival times**, `OPTIMIZED` reaches **`2.35 s` faster** (**Wilcoxon $p = 1.10 \times 10^{-4}$**). Restricted strictly to collision-free mutually Safe-Reach pairs (`n = 90`), the paired difference is **`-2.27 s`** (**Wilcoxon $p = 2.35 \times 10^{-4}$**).
  - **Safe-Reach:** `OPT-only = 13`, `UNI-only = 5` → **Exact McNemar $p = 0.0963$** (`+7.2%` positive effect, does **not** reach statistical significance at $\alpha = 0.05$ on this split alone).

### 2. Exploratory Pooled Analysis (`N = 160` Unseen Seeds: `400–449` + `500–609`)

Pooling the initial unseen set [`final_50seeds_400_449_harmonic_al_psf015.csv`](published_v1.0.0/final_50seeds_400_449_harmonic_al_psf015.csv) (`OPT 46/50 [92.0%]` vs. `UNI 40/50 [80.0%]`, `Rmax = 0.439` OPT / `0.246` UNI) with the pre-registered `500–609` set yields an **exploratory pooled** evaluation over `160` unseen seeds (`176,160` ticks/mode):

| Strategy | Safe-Reach (`95% Wilson CI`) | Collision (`95% CI`) | $d_{\min}$ [m] | $t_{\text{reach}}$ [s] (all reached) | `Rmax` (mean / P95) | `INFEAS` |
|---|---|---|---:|---:|---:|---:|
| **`OPTIMIZED`** | **149/160 (93.1%, [88.1, 96.1]%)** | **3/160 (1.9%, [0.6, 5.4]%)** | `0.221 ± 0.069` | **`46.05 ± 4.08`** (`n=152`) | `0.328 / 1.775` | **`0.74%`** (`1,305/176,160`) |
| **`UNIFORM`** | 135/160 (84.4%, [78.0, 89.2]%) | 5/160 (3.1%, [1.3, 7.1]%) | `0.225 ± 0.069` | `48.51 ± 3.36` (`n=140`) | `0.217 / 1.612` | **`3.04%`** (`5,354/176,160`) |

- **Exploratory Pooled Paired Tests (`N = 160`):** Safe-Reach `OPT-only = 21`, `UNI-only = 7` (**Exact McNemar $p = 0.0125$**); `t_reach` **`-2.48 s`** on **`n = 133` valid finite-arrival pairs** (**Wilcoxon $p = 1.38 \times 10^{-6}$**; `n = 128` collision-free pairs: `-2.48 s`, $p = 2.09 \times 10^{-6}$); `INFEAS` **4.1× lower** (**Wilcoxon $p = 1.48 \times 10^{-26}$**). Because `400–449` was used to size `500–609`, this pooled test is reported explicitly as *exploratory*.

<p align="center">
<img src="../assets/readme/v100_statistical_benchmarks.png" width="840" alt="Summary of Safe-Reach CIs, PSF INFEAS distributions, non-sinusoidal generalization, and single-worker real-time timing.">
</p>

### 3. Out-of-Model Generalization: Non-Sinusoidal Obstacles (`N = 20`, Seeds `650–669`)

To test robustness beyond pure sinusoids, dynamic obstacles follow an **asymmetric trapezoidal stop-and-go piecewise-linear wave** (stop plateaus + sharp velocity corners, synchronized in C and MuJoCo). Sources: [`gen_nonsin_20seeds_650_669_harmonic.csv`](published_v1.0.0/gen_nonsin_20seeds_650_669_harmonic.csv), [`gen_nonsin_20seeds_650_669_cv.csv`](published_v1.0.0/gen_nonsin_20seeds_650_669_cv.csv).

| Predictor | Strategy | Safe-Reach (`95% CI`) | Collision | $d_{\min}$ [m] | $t_{\text{reach}}$ [s] | `Rmax` | `CV_fin` | `INFEAS` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| **Online Harmonic EKF** | **`OPTIMIZED`** | **19/20 (95.0%, [76.4, 99.1]%)** | **0/20 (0.0%)** | `0.223` | **`46.78`** | `0.087` | `0.00006` | **`0.87%`** |
| **Online Harmonic EKF** | **`UNIFORM`** | 15/20 (75.0%, [53.1, 88.8]%) | **0/20 (0.0%)** | `0.214` | `49.87` | `0.052` | `0.00009` | `4.16%` |
| CV Baseline | `OPTIMIZED` | 8/20 (40.0%, [21.9, 61.3]%) | 4/20 (20.0%) | `0.057` | `50.32` | `4.476` | `0.01650` | `18.00%` |
| CV Baseline | `UNIFORM` | 11/20 (55.0%, [34.2, 74.2]%) | 4/20 (20.0%) | `0.072` | `51.69` | `3.305` | `0.01457` | `26.63%` |

Online Harmonic EKF retains `0.0%` collision and high Safe-Reach (`95%` OPT / `75%` UNI), outperforming CV (`40–55%` Safe-Reach, `20%` collision), with `OPT` cutting `INFEAS` by **4.8×** (Wilcoxon $p = 8.81 \times 10^{-5}$) and reaching `3.82 s` faster across the `n = 14` valid arrival pairs ($p = 2.32 \times 10^{-3}$).

## Real-Time Benchmark

Measured on a **single worker (`--workers 1`)** on seeds `400–409` (`11,010` ticks/mode) to eliminate multi-process CPU/cache contention. Source: [`final_10seeds_400_409_1worker_harmonic_al_psf015.csv`](published_v1.0.0/final_10seeds_400_409_1worker_harmonic_al_psf015.csv).

> [!NOTE]
> - Seeds `400–409` are a **subset of the `400–449` evaluation set** used strictly for unbiased real-time timing measurement, not an additional independent validation split.
> - **Metric definitions:** `Mean Episode P99` averages the per-episode 99th-percentile column (`solve_p99_ms`) across episodes, whereas `Global Tick P99` computes the 99th percentile over all `11,010` pooled ticks. **`Solver + PSF Time`** (`out.solve_time_ms`) times `joint_nmpc_step()` + `joint_nmpc_enforce_post_smc_feasibility()` inside C; **`End-to-End Controller Step Time`** (`runner.step_pre` wall-clock) additionally includes 12D ES-EKF, 20-obstacle Online Harmonic EKF, Horizon Covariance/Top-10 selection, 6-DOF SMC, and Python/`ctypes` marshaling (`~0.60–0.63 ms` mean overhead).

| Scope & Strategy | Mean [ms] | Mean Episode P99 [ms] | Global Tick P99 [ms] | Max [ms] | Deadline Miss (`> 50 ms`) |
|---|---:|---:|---:|---:|---:|
| **Published CSV — Solver + PSF (`OPTIMIZED`)** | **`9.80`** | **`32.60`** | — *(ep-level CSV)* | `64.76` | `0.209%` (`23/11,010`) |
| **Published CSV — Solver + PSF (`UNIFORM`)** | **`9.36`** | **`25.82`** | — *(ep-level CSV)* | `51.07` | `0.018%` (`2/11,010`) |
| **Tick-Level Profile — Solver + PSF (`OPTIMIZED`)** | `9.81` | `32.06` | **`32.52`** | `63.56` | `0.209%` (`23/11,010`) |
| **Tick-Level Profile — End-to-End Controller (`OPTIMIZED`)** | **`10.41`** | — | **`33.19`** | `64.24` | `0.218%` (`24/11,010`) |
| **Tick-Level Profile — Solver + PSF (`UNIFORM`)** | `9.62` | `26.58` | **`27.76`** | `54.80` | `0.064%` (`7/11,010`) |
| **Tick-Level Profile — End-to-End Controller (`UNIFORM`)** | **`10.24`** | — | **`28.49`** | `55.49` | `0.073%` (`8/11,010`) |

<p align="center">
<img src="../assets/readme/v100_safety_profile.png" width="840" alt="Physical clearance distribution, peak risk Rmax distribution with 0.10 nominal budget line, and 4-stage PSF action breakdown on N=110 unseen seeds.">
</p>

## Reproducibility & Cross-Platform Determinism

- **Immutable Published Datasets:** All 7 original CSVs reside in [`benchmarks/published_v1.0.0/`](published_v1.0.0/) alongside [`manifest.json`](published_v1.0.0/manifest.json) and [`SHA256SUMS`](published_v1.0.0/SHA256SUMS). New local runs write to `ccmpc_c/outputs/` (gitignored) and `make clean` only removes `ccmpc_c/build/`.
- **Exact Original Environment:** `Windows-11-10.0.26100-SP0` (x86_64), `Python 3.12.12`, `MuJoCo 3.10.0`, `NumPy 2.5.1`, `SciPy 1.18.0`, `MATLAB R2025a lcc64` (`-c -nodeclspec -Zp8 -dll -DNDEBUG -noregistrylookup`), exact pinned packages in [`requirements-lock.txt`](../requirements-lock.txt).
- **Same-Platform vs. Cross-Platform Determinism:** Within any fixed `(OS, C compiler + flags, libm, MuJoCo version)` tuple, runs are **bit-for-bit identical** across repeated executions and between `--workers 1` and `--workers 8`. Across different compilers/math libraries (e.g., Windows `lcc64`/MSVCRT + `MuJoCo 3.10.0` vs. Linux `GCC -O3`/glibc + `MuJoCo 3.17.0`), a 1-ULP IEEE-754 rounding difference ($`2.22 \times 10^{-16}`$ in `slot_sigma_w` at tick `k = 0`) can amplify at non-smooth SPG/AL/PSF switching thresholds on borderline seeds (e.g., Seed 500; full tick-by-tick audit in [TECHNICAL_REPORT.md](../TECHNICAL_REPORT.md#4-reproducibility--cross-platform-determinism-audit)).

## Research Limitations

- **No Full-Flight Probabilistic Safety Guarantee:** Although mean per-tick residual is very small (`CV_fin = 0.00043` on `500–609`), episode peak model risk `Rmax` **still exceeds the nominal `0.10` budget on rare cycles** (`Rmax = 0.439` mean on `400–449`, `0.277` mean / `1.711` P95 on `500–609`). Continuous recursive feasibility is not guaranteed (`INFEAS = 0.68%` OPT / `2.85%` UNI on `500–609`; rare collisions `0.9%` / `1.8%`).
- **Statistical Significance Scope:** On the pre-registered `N = 110` split alone (`500–609`), `OPTIMIZED` achieves highly significant gains in `INFEAS` ($p = 9.29 \times 10^{-19}$) and `t_reach` ($p = 1.10 \times 10^{-4}$ over `n = 92` valid pairs), whereas Safe-Reach (`93.6%` vs. `86.4%`, exact McNemar $p = 0.0963$) does not reach $\alpha = 0.05$ without exploratory pooling (`N = 160`, $p = 0.0125$).
- **Perception Scope:** Obstacle initial positions and dimensions are supplied at $t = 0$ with noisy 3D measurements (`0.05 m` std) updated every tick; vision-occluded perception outside the camera frustum is left to future work.
- **Software-Only Evaluation:** All benchmarks run in Pure-C and MuJoCo 3D on desktop hardware; onboard embedded RTOS and physical flight experiments remain future work.

## Commands (from the repository root)

```bash
# 1. Verify published dataset SHA-256 integrity and frozen regression invariants
pytest ccmpc_c/tests/e2e/test_v100_regression.py -v

# 2. Run the full cross-platform E2E suite (Ubuntu / macOS / Windows)
pytest ccmpc_c/tests/e2e -v

# 3. Reproduce Pre-Registered N=110 Unseen Seeds (writes to ccmpc_c/outputs/, never overwrites published CSVs)
python ccmpc_c/scripts/run_monte_carlo_c_mujoco.py \
  --scenario narrow --seeds 110 --start-seed 500 --workers 8 \
  --wind-acc-std 0.35 --delta-max 0.005 --no-dist --no-homotopy \
  --pred-model harmonic --enable-al --enable-feas-gate --psf-horizon 3 \
  --obs-motion sin --csv ccmpc_c/outputs/repro_110seeds_500_609.csv

# 4. Regenerate all 300-DPI figures from benchmarks/published_v1.0.0/
python ccmpc_c/scripts/generate_v100_figures.py
```
