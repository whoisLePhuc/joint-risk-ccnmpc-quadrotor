# Experiment protocol (written before the runs below were started)

Seeds 100-399 were used for exploration (they motivated dropping the g_w hinge). They are not reused.

| Run | Seeds | Question |
|---|---|---|
| E1 `eps_sweep` | 400-699 | risk modes x eps in {0.01, 0.02, 0.05, 0.10, 0.20}, Narrow, 20 obstacles |
| E2 `density` | 700-999 | 8/12/16/20 obstacles, eps chosen from E1 only |
| E3 `ablation` | 1000-1299 | filter R (IAKF / fixed) and SMC on/off, with working wind and torque |
| E4 `solver` | instances from seeds 1300-1319 | SPG vs IPOPT on identical NLP instances |

Outcomes are exclusive: safe / collision / timeout (45 s). Same disturbances per seed for every mode.

## Decision rule for E1 (OPT vs UNI)
For each mode the five eps values trace a curve (collision rate, safe rate). Estimand D = mean over
the overlapping collision-rate range of safe_OPT(c) - safe_UNI(c), linear interpolation between the
points sorted by collision rate. 95% CI by bootstrap over seeds (2000 resamples, whole seeds).

* CI of D entirely above 0: keep the thesis "allocation is less conservative at equal safety".
* CI contains 0 or lies below: switch to the analysis paper "when does risk allocation help in
  soft-constrained CC-NMPC".
* If the overlap is narrower than 2 points in more than half of the resamples, D is declared not
  identifiable and the rule falls back to the paired McNemar test on safe rate at each common eps,
  Holm-corrected; the thesis is kept only if at least one eps favours OPT and none favours UNI in
  safe rate or collision rate.

---
## E1 verdict (applied as written above)
D(OPT-UNI) = +1.3 points, 95% CI [-2.5, 6.0], identifiable in 72% of resamples. The CI contains 0:
the paper is the analysis paper. eps for E2/E3: 0.02 (fewest collisions) and 0.10 (repo default).

## Added after E1, written before running
E2 uses OPT, UNI, IRA (DIRECT_N is covered by E5). n = 20 doubles as a replication of E1.

E5 `mechanism`, seeds 1400-1699, eps = 0.10 unless noted.
* H1: OPT and DIRECT_N minimise (nearly) the same function but behave differently because the
  alternation tests steps against J(U+, delta*(U)), which charges any increase of a p_i even when
  budget is left. Prediction: with `full_linesearch` (test V instead) OPT moves to DIRECT_N, i.e.
  OPT_V collides more often than OPT. If OPT_V is not worse than OPT, H1 is rejected.
* H2: IRA does not lose to OPT although it runs fewer iterations; `*_long` (>=104, <=256
  iterations) checks whether the ranking of OPT, UNI and IRA depends on the iteration count.
* H3: the risk-independent core margin hides eps. Prediction: without it, the collision-rate
  change between eps = 0.02 and 0.10 is larger than with it.

E3 is run with OPT, eps = 0.10, n = 12 obstacles (fixed before seeing E2, to leave room for
effects that timeouts would hide at n = 20).

---
## Results against the predictions (added after the runs)
* H1 supported: OPT_V collides more than OPT (+7.0 points [1.3, 12.7], Holm p = 0.044) and does not differ
  significantly from DIRECT_N.
* H2: no pairwise ranking of OPT, UNI and IRA changes significantly with the longer iteration limits.
* H3 not supported: extra eps effect +3.7 [-3.3, 11.3] for OPT, -0.7 [-7.3, 6.0] for UNI.
* E2: no density favours OPT significantly; n = 8 with eps = 0.10 favours UNI and IRA.
* Not planned in advance: E6 (benefit set) and the pooled n = 20 comparison (`analyse.py pooled`).

---
## Second round (written before the runs of E7-E9)
Reason: a check of the draft showed that Prop. 2 was over-used. Over-budget plans have about 200 active pairs of which
3-5 carry the excess, so the closed form n*phi((S-eps)/n) (DIRECT_N) never applied there; the allocation penalty was
about 5.7 times larger (median). The claims that DIRECT_N is equivalent to OPT, and that E4 confirms it, are withdrawn. The
draft also could not say whether allocation fails to help because of the unfinished solver, the penalty weight, or the scene.

Random maps: 14 obstacles, one map per seed, 60 s limit. The density was chosen from a pilot with UNI only (seeds
1900-1943, eps = 0.05, n = 8, 10, 12, 14: safe 98, 91, 84, 68 %) because it leaves room for changes in both directions.

* E7 `generality`, seeds 2000-2299. Risk-hinge weights x 0.1, 1, 10; OPT and UNI at five budgets, IRA at weight 1.
  Estimand D(OPT-UNI) at equal collision rate as in E1, per weight.
  H4: at weight 1 the CI of D contains 0 again. If the 90 % CI lies inside +-5 points we call the modes practically equivalent.
  H5: allocation helps more as the penalty hardens: D(weight 10) - D(weight 0.1) > 0 (bootstrap CI).
  If D is not identifiable (overlap < 2 points in more than half of the resamples), report paired tests per budget instead.
* E8 `converged`, seeds 2300-2599, eps = 0.02 and 0.10. Every NLP solved by IPOPT, against the real-time solver.
  H6: with converged solves OPT gains on UNI: OPT-UNI in safe rate is > 0 with IPOPT and larger than with the real-time
  solver (interaction). Collision rates are reported next to it; a gain in safe rate that comes with a significant rise
  in collisions is not counted as a benefit.
* E9 `replication`, narrow scene of E1, seeds 2600-3199 (n = 600), eps = 0.10.
  H1r: OPT_V collides more than OPT (the only confirmatory test, two-sided 0.05).
  OPT_V_free (0 <= delta_i <= eps, no other bounds) is the pure penalty of Prop. 2; it and DIRECT_N are descriptive.

---
## Second round: results against the predictions (E7 and E9; E8 still running)
* H1r NOT confirmed: OPT_V - OPT in collision rate = -1.7 points [-5.8, 2.5], p = 0.48, n = 600. The E5 result (H1) did
  not replicate; both seed sets together give +1.2 [-2.2, 4.6]. The claim that the acceptance test changes the collision rate is withdrawn.
* H4 NOT confirmed: on random maps at weight 1, D(OPT-UNI) = +6.9 [2.4, 9.8]. D is identifiable in only 45 % of the resamples, so the
  fallback applies: OPT has more safe flights at eps = 0.01, 0.02, 0.05 (Holm p = 0.024, 0.015, 0.005), and more collisions only at 0.02
  (3.0 against 0 %, p = 0.020). Allocation helps in this scene. The first-round conclusion holds for the narrow scene only.
* H5 not supported: D(weight 10) - D(weight 0.1) = +0.8 [-4.3, 5.9].
* E8 was stopped once by the system for lack of memory (22 workers of 250 MB) after 44 episodes and resumed with 10 workers. Nothing else changed.
* Averages over the five budgets of E7 are post hoc.
* E8 was stopped a second time by the system for lack of memory after 564 of 2400 episodes and resumed with 4 workers. The solver has no time limit, so the
  number of workers does not affect outcomes. Only the number of finished episodes was read in between, not their outcomes.

---
## Third round (written before the runs of E10 and E6b, after an independent review of the draft)
Reason: the review found, and a recomputation confirmed, that (a) IRA - UNI had never been computed on the fixed map, where it is positive
(E1: D = +8.2 [3.0, 12.1], post hoc); (b) IRA may stop after 6 iterations per pass (203 of 413 E4 problems) while UNI needs 26, so
IRA - UNI mixes allocation with iteration count; (c) in E7, UNI at weight 0.1 has the same safe rate as OPT at weight 1 and fewer collisions
(post hoc: safe +1.1 [-1.5, 3.5], collision +1.8 [1.0, 2.7] for OPT); (d) no allocation-free mode was flown on random maps.

E10 `confounds`, new seeds 3200-3499 (300 new random maps; the same seeds on the fixed map with 20 obstacles). Random: eps = 0.02, 0.05, 0.10 and
UNI, UNI_short, IRA, IRA_full, OPT, DIRECT_N, UNI_w0.1, OPT_w0.1. Fixed: eps = 0.02, 0.10 and the first four modes.
UNI_short = UNI with min_iters 6. IRA_full = IRA with 26-64 iterations per pass (UNI exactly when nothing is reallocated).
Estimand: difference in rate per seed, averaged over the budgets, at equal nominal budget. 95 % bootstrap CI over seeds; p from a sign-flip
permutation test on the per-seed averages. Primary family, random maps, safe rate, Holm over four:
  H7  OPT - UNI > 0          (replication of E7)
  H8  DIRECT_N - UNI > 0     (any scheme that is free on B helps; no allocation needed)
  H9  IRA_full - UNI > 0     (allocation helps at matched iterations)
  H10 UNI_short - UNI > 0    (stopping early helps without allocation)
Collision rates of the same four contrasts form a second family (Holm over four). A gain in safe rate with a significant rise in collisions is not called a benefit.
  H11 OPT - UNI_w0.1: predicted CI of the safe difference contains 0 and OPT collides more. If the 90 % CI of the safe difference lies in +-5 points
      we say that re-weighting UNI replaces allocation.
Everything else (OPT_w0.1, IRA, fixed map) is descriptive.
E6b (descriptive): the statistics of E6 on random maps, seeds 1800-1859, eps = 0.02 and 0.10, OPT and UNI.
Not replaced: the first-round and second-round results stay in the paper with their original rules.

Correction to the text of the second round: "3-5 carry the excess" was a first estimate. With the definition used in the paper (residual at least half
the largest one) `check_theory.py` gives a median of 9 (quartiles 5 and 11). No rule depended on it.

### Verdicts of the third round (E10, 9600 flights; E6b, 240 flights), by the rules above
Random maps, average over eps = 0.02, 0.05, 0.10, minus UNI, points:
| | safe | Holm p | collision | Holm p | verdict |
|---|---|---|---|---|---|
| H7 OPT | +5.7 [2.9, 8.6] | .0012 | -1.4 [-2.6, -0.3] | .079 | confirmed |
| H8 DIRECT_N | +6.6 [3.4, 9.8] | .0004 | +0.7 [-0.6, 1.9] | .76 | confirmed: no allocation variable is needed |
| H9 IRA_full | +4.4 [1.7, 7.3] | .0098 | -1.9 [-3.1, -0.8] | .011 | confirmed as written, see E11 for a remaining confound |
| H10 UNI_short | +0.8 [-2.3, 3.9] | .68 | -0.3 [-1.8, 1.1] | .77 | not confirmed |
H11 OPT - UNI_w0.1: safe +0.7 [-2.3, 3.6], 90 % CI [-1.8, 3.1] inside +-5; collision +1.1 [0.2, 2.1]. Confirmed: re-weighting UNI replaces allocation at the original weight.
Descriptive: OPT_w0.1 - UNI_w0.1 safe +4.7 [2.1, 7.3], collision -0.2 [-0.6, 0.0]; OPT - DIRECT_N collision -2.1 [-3.3, -1.0]; the significant rise in collisions of E7 at
eps = 0.02 (+3.0) did not come back (-3.0 [-5.3, -1.0]). Fixed map: IRA - UNI safe +7.8 [3.3, 12.3], UNI_short - UNI +4.8 [0.7, 9.2], IRA_full - UNI +0.8 [-3.7, 5.3].
E6b: 44-48 % of the returned plans are in B on random maps, as on the fixed map with 20 obstacles (41-47 %). The frequency of B does not explain the difference between the scenes.

## E11 (written after E10, before its run): a remaining confound of H9
IRA_full has 26-64 iterations per pass but up to four passes, so up to 256 in total, while UNI has at most 64. UNI_long = UNI with min_iters 104 and iter_budget 256 (the same total limits),
random maps, eps = 0.02, 0.05, 0.10, the seeds of E10 (paired with them). One comparison: IRA_full - UNI_long, safe rate, average over budgets. If its 95 % CI is above 0, allocation helps IRA beyond
its iterations. Otherwise H9 is reported as not separable from the number of iterations. H7 is not affected: OPT and UNI have the same limits. UNI_long - UNI is descriptive.
Note on E8: stopped a third time by the system for lack of memory after 1292 of 2400 episodes (E10 was stopped with it after 8866 of 9600), then resumed with 7 and later 14 workers. IPOPT is limited by iterations,
not by time. Outcomes of E8 were not read in between.

E11 verdict (900 flights): IRA_full - UNI_long safe +4.1 [1.4, 6.9], p = .004: allocation helps IRA beyond its iterations. Its lower collision rate does not: IRA_full - UNI_long -0.2 [-1.2, 0.7],
UNI_long - UNI -1.7 [-2.8, -0.6]. More iterations did not raise the safe rate of UNI (+0.3 [-2.2, 2.8]). Descriptive: OPT - UNI_long safe +5.3 [2.2, 8.6], collision +0.2 [-0.7, 1.1].

## Fourth and last round, E12 (written before its run, after a second review of the draft)
The review recomputed the numbers without a substantive mismatch, but showed three gaps: (1) the explanation "OPT and DIRECT_N gain because they do not charge plans in B" is not separated from "their penalty is softer";
DIRECT, free on B but stiff, was never flown on random maps; (2) weight 0.1 is the edge of the grid, so tuned schemes were not compared, and DIRECT_N was flown at one weight only; (3) on the fixed map with 12 obstacles
IRA - UNI is +9.8 [4.3, 15.3] in safe rate (post hoc, E2) and there is no control for iterations at that density. No further round will be added for this paper; what E12 leaves open is reported as open.

Random maps, seeds of E10 (3200-3499, paired with its flights), eps = 0.02, 0.05, 0.10: DIRECT at weights 1 and 0.1; DIRECT_N at 0.1 and 0.03; OPT and UNI at 0.03 and 0.01.
Fixed map, 12 obstacles, the same seeds, eps = 0.02 and 0.10: UNI, UNI_short, IRA_full.
All contrasts are averages over the budgets, with bootstrap CI and sign-flip p.
  H12 (primary) DIRECT - UNI, weight 1. "Free on B is enough" predicts safe > 0 without a significant rise in collisions. If DIRECT does not gain, or gains with significantly more collisions, freedom on B alone does not
      explain the gain, and the softness of the penalty above the budget matters as well.
  H13 (primary) tuned OPT - tuned UNI, safe rate: prediction > 0. H14 (primary) tuned OPT - tuned DIRECT_N, safe rate, two-sided, no prediction. Holm over H12-H14 (safe rate).
      Tuning by cross-fitting: even and odd seeds are two halves; in one half the weight with the highest safe rate averaged over the budgets is chosen for each mode (ties: fewer collisions), and the outcome is taken from the other half.
      Weights: OPT and UNI 1, 0.1, 0.03, 0.01; DIRECT_N 1, 0.1, 0.03. Collisions are reported next to each. The CI resamples seeds with the two weight choices held fixed.
  H15 fixed map, 12 obstacles: IRA_full - UNI, safe rate. CI above 0: allocation helps there at matched iterations per pass. Otherwise: not shown. UNI_short - UNI is descriptive.

## E8 verdict (2400 flights; analysed only after all were finished; seeds 2300-2599)
H6 NOT confirmed. OPT - UNI in safe rate with IPOPT: +2.3 [-2.3, 7.0] (eps 0.02, Holm p = .80) and +6.3 [1.3, 11.0] (eps 0.10, .073); real-time solver +2.3 [-2.3, 7.0] and +5.3 [0.3, 10.3]. Interaction 0.0 [-7.0, 7.0] and +1.0 [-6.3, 7.7].
Averaged over both budgets (post hoc): +4.3 [0.3, 8.5] with IPOPT, +3.8 [0.0, 7.8] in real time. No collision difference OPT - UNI is significant.
Unexpected: IPOPT lowers the safe rate of both modes by 13-15 points (Holm p <= .0001 at each budget), into timeouts; collisions of OPT -1.8 [-3.2, -0.7] (average, post hoc), of UNI +0.2 [-1.2, 1.5].
Replay of 8 flights (`e8_failures.py 0..7`): 8349 solves, none failed, none fell back to the built-in solver; outcome and end time equal to the stored rows.
Post hoc over the three sets of random maps (E7, E8 real time, E10; 900 maps, eps 0.02 and 0.10): OPT - UNI safe +5.2 [3.2, 7.3], collision +0.2 [-0.6, 1.1].

## E12 verdicts (9000 flights), by the rules above
* H12: DIRECT - UNI safe +2.1 [-1.2, 5.4] (Holm p = .72), collision +4.6 [2.6, 6.7] (Holm p = .0006). Freedom on B alone does not explain the gain; the softness of the penalty above the budget matters as well.
* H13 NOT confirmed: tuned OPT - tuned UNI safe +1.6 [-0.9, 4.1] (Holm p = .72), collision +0.4 [0.1, 0.9] (.26). Weights chosen on even / odd seeds: OPT 0.1 / 0.03, UNI 0.03 / 0.03, DIRECT_N 0.03 / 0.1.
* H14: tuned OPT - tuned DIRECT_N safe -0.8 [-3.2, 1.7] (.72), collision +0.2 [-0.3, 0.9] (.73). No difference shown.
* H15 not shown: fixed map, 12 obstacles, IRA_full - UNI safe -0.8 [-6.3, 4.7]; UNI_short - UNI +7.2 [1.3, 13.0]. As with 20 obstacles, the gain of IRA on this map goes with fewer iterations, not with allocation.
* Descriptive, equal weights, OPT - UNI safe: +4.7 (0.1), +3.1 [0.7, 5.7] (0.03), +2.1 [-0.7, 5.0] (0.01).
Main conclusion of the study: allocation helps against uniform allocation at the untuned weight; with a tuned weight no advantage was shown (gains up to about 4 points are not excluded), and a penalty on the sum does as well.

## Post hoc checks after the last review (`posthoc.py`, output `paper/results/posthoc.txt`; no new flights)
* H13 is fragile. OPT has the same safe rate at weights 0.1 and 0.03 (82.8 %). The planned even/odd split gives +1.6; random halves give +3.4 on average (2 % of them are as low as the planned one), 5, 10, 20 folds and leave-one-out +2.5, +1.7, +1.0, -1.4.
  OPT at 0.1 minus UNI at 0.03 (its best weight on these maps): +3.1 [0.6, 5.8]. The planned test stays the primary result, but it is reported as inconclusive. The sentence "with a tuned weight no advantage was shown" under E12 is true and must not be read as absence.
* H14 is stable: no split shows an advantage of OPT over DIRECT_N.
* Fixed map, 20 obstacles, eps 0.10, all 1500 seeds (E1, E2, E5, E9): OPT - UNI safe +4.0 [1.2, 6.8], collision +6.7 [4.2, 9.1].
* E8, averages: change of OPT - UNI through IPOPT safe +0.5 [-5.0, 6.2], collision -2.0 [-3.8, -0.3].
