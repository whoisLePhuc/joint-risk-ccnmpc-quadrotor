# Protocol of the guidance experiments (D1-D2 written before their runs; D3 added later, see its section)

## Design, fixed before the runs
`UNI/sum+G`: optimiser with uniform shares, filter with the sum test, and the committed guidance G: when the guidance finds no free line it keeps the
chosen side for 4 s (`guide_hold_s=4`); if the vehicle advanced less than 0.5 m in a hold, the next hold takes another side (`guide_switch=1`).
The values come from exploration on seeds 4000-4079 and 4100-4219 (random maps, 14 obstacles), which are not reused. There G had 97 of 120 safe flights against 71 without it.
Rejected in exploration: left/right/over seeds, stronger lane memory, stepping back, holds of 15 s. G has never been flown on the fixed map, with OPT, or at another density.

## D1 `d1_main` (confirmatory)
New seeds 7000-7599. Fixed map (20 obstacles) and random maps (14). Cells: OPT/sum (released), UNI/sum, UNI/sum+G, OPT/sum+G. eps = 0.10.
Flights end after 110 s (fixed) or 120 s (random). Primary outcome: safe arrival within 55 s or 60 s, the limits of the earlier study. Secondary: safe arrival within the full time (late or stuck?).
Contrasts per scene:
* C1 UNI/sum+G - UNI/sum: effect of the guidance. Prediction: > 0 on random maps; no prediction on the fixed map.
* C2 UNI/sum+G - OPT/sum: the design against the release. Prediction: > 0 on random maps.
* C3 OPT/sum+G - UNI/sum+G: prediction: equivalent, 90 % CI inside +-5 points, i.e. optimised allocation is still not needed.
95 % bootstrap CI over seeds, sign-flip permutation p, Holm over the six tests. The six contrasts in collision rate (whole flight) form a second family.
Rule: G is called an improvement in a scene only if C1 is significant and the upper limit of its collision difference is below +2 points.

## D2 `d2_density` (descriptive)
Random maps with 10 and 18 obstacles, seeds 7000-7299, OPT/sum, UNI/sum, UNI/sum+G, same limits.

## Verdicts
Safe within the limit, points, 95 % CI:
* C1: +10.0 [7.0,13.2] fixed, +15.8 [12.0,19.5] random, both Holm p < 0.001. Collision difference -0.3 [-1.3,0.5] and 0.0 [-0.5,0.5]. By the rule, G is an improvement in both scenes.
* C2: +6.5 [3.7,9.3] fixed, +14.3 [10.7,18.0] random, both Holm p < 0.001.
* C3: 90 % CI [-2.8,0.8] and [-2.8,1.7], inside +-5: equivalent. Optimised allocation is not needed with G either.
* Full time: fixed map all cells 99.2-99.5 % (G only saves time there); random maps 86.7 against 74.8 % (C1 +11.8 [8.3,15.3]), so G also frees stuck vehicles.
* D2 (descriptive), C1: +12.3 [8.7,16.3] with 10 obstacles, +14.3 [9.0,19.7] with 18. With 18 obstacles 47 % of the flights still miss the limit.

## D3 `d3_share` (added after the results of D1 were known, written before the D3 runs)
Reason: D1 has G only under the sum test. If G also rescues the share test, the acceptance test matters less than the main experiment F1 of the analysis paper says.
Cells UNI/share and UNI/share+G, same scenes, limits and seeds 7000-7599 as D1, so each seed gives a 2x2 design test x guidance (2400 flights).
Contrasts per scene, safe within the limit, Holm over the six:
* E1 UNI/sum+G - UNI/share+G: does the test still matter with G? Prediction: > 0 in both scenes.
* E2 UNI/share+G - UNI/share: does G help under the share test? Prediction: > 0 on random maps.
* E3 (UNI/sum+G - UNI/sum) - (UNI/share+G - UNI/share): interaction, no prediction.
Reading: if the interval of E1 contains zero in a scene, the paper must say that G makes the test unimportant there. Collisions are a second family, full time is secondary.

### Verdicts of D3
* E1: +14.0 [10.8,17.2] fixed, +19.7 [16.2,23.2] random, Holm p < 0.001: the test still matters with G.
* E2: +10.0 [5.7,14.5] fixed, +15.8 [12.2,19.5] random, Holm p < 0.001: G helps under the share test too.
* E3: 0.0 [-5.2,5.2] fixed, 0.0 [-4.3,4.3] random. The exact zeros are a coincidence: the discordant pairs behind them differ (fixed 128/68 against 77/17, random 123/28 against 122/27).
* Full time, random: E1 +15.7 [12.5,18.8], E2 +17.2 [13.5,20.8], E3 -5.3 [-9.5,-1.3] (Holm p = 0.052). No contrast in collisions is significant.

## D4 `d4_blocks` and D5 `d5_stopgo` (written after D1-D3, before the D4-D5 runs)
Question: which blocks of the design `full` = UNI/sum+G does the performance need, and is the timed commitment better than a cost discount?
New seeds 8000-8399, scenes and limits as in D1, 400 flights per cell. Cells of D4: `full`; `no_ekf` (constant-velocity prediction); `no_smc`; `no_filter`; `no_guide` (the target is the goal);
`keep` (instead of G: the cost of the passage chosen before is multiplied by 0.05, after de Groot et al. eq. 12, our implementation inside this guidance planner);
`no_commit` (UNI/sum); `plain` (uniform chance-constrained NMPC alone: constant velocity, no SMC, no filter, no guidance planner); `release` (v1.0.2, OPT/sum).
Tuning is on the pilot seeds 4100-4219 for both rules: best of six holds 97/120 (4 s with switch), best of six discounts 87/120 (0.05; a plateau below 0.2).
Contrasts per scene, `full` minus the other: B1 no_ekf, B2 no_smc, B3 no_filter, B4 no_guide, B5 keep. Outcome 1 safe within 55 / 60 s, outcome 2 collision over the whole flight.
Each outcome is one family of ten tests, Holm. 95 % bootstrap CI over seeds, sign-flip p. The other contrasts (no_commit, plain, release) are secondary and uncorrected.
Predictions: B1 and B4 > 0 for outcome 1 in both scenes; B1 < 0 for collisions; B2, B3: no prediction (an earlier study found no measurable effect of the filter); B5 > 0 on random maps.
Reading: a block is called needed in a scene only if one of its two contrasts is significant in favour of `full`. Blocks without such evidence are reported as such, not removed from the tables.

D5: the obstacles stop and go (asymmetric trapezoidal wave) instead of a sine, which is outside the model of the EKF. Cells `full` and `no_ekf`, same seeds. Contrast B1 per scene for both outcomes, Holm over the four tests. Prediction: B1 > 0 for outcome 1, smaller than in D4.

T1: computing time, one process, nothing else running, seeds 8000-8009, random maps and the fixed map, `full` and `release`; mean, 99th percentile, maximum of the complete controller step and share of steps over 50 ms. Descriptive.

## D6 `d6_backup` (planned after D4 was known, written before the D6 runs)
Reason: D4 shows no measurable benefit of the filter in the full design (B3). Does it help when another block fails?
Cells `no_ekf_no_filter` and `no_guide_no_filter`, seeds and scenes of D4, paired with `no_ekf` and `no_guide` of D4. Contrasts per scene, with filter minus without:
F1 no_ekf - no_ekf_no_filter, F2 no_guide - no_guide_no_filter, each for collision and on-time arrival; Holm over the eight tests.
Prediction: fewer collisions with the filter in F1 on the fixed map. If no contrast is significant, the paper must say that the filter showed no benefit in any tested condition.

### Verdicts of D4-D6 and T1 (full table: `python analyse_blocks.py`)
* B1 EKF: fixed map +17.2 [12.2,22.0] on time, -7.2 [-10.2,-4.5] collisions (needed); random maps not significant. Prediction held on the fixed map only.
* B2 SMC: +73.5 [68.8,78.0] and +25.5 [20.5,30.5] on time (needed in both); no effect on collisions.
* B3 filter: no evidence of a benefit; random maps -2.5 [-4.5,-0.8] on time, Holm p = 0.05.
* B4 guidance planner: +36.2 [30.8,41.8] and +17.2 [11.8,22.8] on time, collisions -5.5 [-8.2,-3.0] on the fixed map (needed in both).
* B5 timed commitment against discount: +9.0 [4.5,13.5] on random maps, +2.0 [-1.5,5.5] on the fixed map. Prediction held.
* D5: fixed map +35.5 [30.2,40.5] on time and -20.5 [-24.5,-16.8] collisions; random maps no difference. The prediction "smaller than in D4" failed on the fixed map (larger).
* D6: none of the eight contrasts is significant; the predicted one is -5.2 [-9.8,-1.0] collisions, Holm p = 0.20. The filter showed no significant benefit in any tested condition.
* T1: design 3.3 ms (fixed) and 1.5 ms (random) on average, 14 of 9163 steps over 50 ms on the fixed map, longest 104 ms.

## D7 `d7_rule` (planned after D1-D6 and an internal review were known, written before the D7 runs)
Reasons: the paper explains the advantage of the rule over the discount by the change of side after a hold without progress, but only the whole rule was tested; and the sliding-mode term has the largest effect of all blocks, so the commitment might need it.
Cells `hold_only` (4 s hold, never forced to another side) and `no_smc_no_commit`, scenes, limits, and seeds of D4, paired with D4. Contrasts per scene, on time:
H1 full - hold_only (what the change of side adds); H2 hold_only - no_commit (what the hold alone does); H3 no_smc - no_smc_no_commit (commitment without the sliding-mode term). Holm over the six.
Secondary, uncorrected: hold_only - keep; all contrasts for final arrival and collision.
Prediction: H2 > 0 and H3 > 0 on random maps; H1: no prediction (on the pilot seeds 97 against 94 of 120).
Reading: if H1 is not significant in either scene, the paper must not explain the result by the change of side.
Time-limit sensitivity (`sensitivity.py`) was added after the runs at a reviewer's request and is descriptive.

### Verdicts of D7 (`python analyse_blocks.py`)
* H1 (change of side): +4.5 [1.2,8.0] on random maps, Holm p = 0.03; 0.0 [-1.8,1.8] on the fixed map.
* H2 (hold alone): +9.0 [5.2,12.8] on random maps, Holm p < 0.001; +5.2 [1.5,9.2] on the fixed map, Holm p = 0.03. Prediction held.
* H3 (commitment without the sliding-mode term): +16.8 [12.0,21.5] and +6.8 [2.2,11.5], Holm p < 0.001 and 0.03. Prediction held.
* `smc_diagnostic.py` (pilot seeds, descriptive): the sliding-mode term does not reduce the tracking error; it makes the vehicle faster.
* All p-values of yes/no contrasts are now exact (binomial) instead of Monte Carlo; no verdict changes.
