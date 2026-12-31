# Protocol of the v1.0.2 study (written before the runs F1-F3)

Controller: release v1.0.2 (tag, commit d989296) in its released configuration: augmented Lagrangian (AL), no distance hinge, no homotopy,
`delta_max` 0.005, harmonic obstacle EKF, safety filter with 0.15 s prefix. The additions of this branch are options; with their default values
the outputs are bit-identical to v1.0.2 (checked over 12 mode/scene/AL combinations of 300 steps).

## Why this study
In v1.0.2 the modes OPTIMIZED and UNIFORM differ in **two** places:
1. optimiser: `delta` is optimised, or fixed at eps/n;
2. acceptance test of the safety filter: OPTIMIZED needs p_i <= 0.005 and sum max(1e-4, p_i) <= eps ("sum test");
   UNIFORM needs p_i <= eps/n, which is 0.0005 for the usual n = 200 ("share test").
The published comparison changes both at once, and its headline metric (infeasible ticks) is the filter's own verdict, so it is measured with a different
ruler for each mode. The study separates the two.

Optimisers: OPT, UNI, and SUM (no allocation variable: one AL constraint sum p_i <= eps with penalty rho/n, plus p_i <= 0.005).
Filter tests: sum, share, off. OPT/sum and UNI/share are the released modes.

## What was seen before writing this
Pilot, seeds 4000-4039 (not reused). Fixed map, safe flights of 40: UNI/share 27, OPT/sum 37, SUM/sum 36. UNI/share on random maps with 12, 14, 16 obstacles: 28, 22, 10.
UNI plans passed the sum test in 98.5 % and the share test in 65 % of the ticks. No cell with a swapped test had been flown.

## Scenes and outcomes
Fixed map: narrow corridor, 20 obstacles, 55 s limit (the scene of the release). Random maps: 14 obstacles, one map per seed, 60 s limit (as in the first study).
Outcomes are exclusive: safe / collision / timeout. All configurations see the same disturbances for one seed. eps = 0.10 unless noted.

## F1 `f1_factorial` (primary)
Seeds 5000-5599, both scenes: OPT/sum, UNI/share, UNI/sum, SUM/sum, OPT/share. Seeds 5000-5299: SUM/share, OPT/off, UNI/off, SUM/off.
Contrasts in safe rate, per scene:
* P1 OPT/sum - UNI/share. Prediction > 0 (the released comparison replicates).
* P2 UNI/sum - UNI/share. Prediction > 0 (loosening the test alone helps the uniform mode).
* P3 OPT/sum - UNI/sum. The effect of allocation in the optimiser under one test. No prediction of sign. P1 = P2 + P3 by construction.
* P4 SUM/sum - OPT/sum. Prediction: equivalent, i.e. the 90 % CI lies inside +-5 points.
95 % bootstrap CI over seeds, p from a sign-flip permutation test, Holm over the eight tests P1-P4 x 2 scenes. The same eight contrasts in collision rate form a second family.
Reading: if P2 > 0 and the CI of P3 contains 0, the released advantage is attributed to the acceptance test. If P3 > 0, allocation in the optimiser helps by itself. If both, both are reported
with their sizes. A gain in safe rate with a significant rise in collisions is not called a benefit.
Secondary, no correction: the same split in the other order (OPT/share); OPT - UNI without filter; share of emergency ticks (`gate3`) of OPT/sum against UNI/share and against UNI/sum
(prediction: the published factor of about 4 falls below 2 under one test); arrival time in pairs where both arrive.

## F2 `f2_budget` and F3 `f3_penalty` (descriptive, random maps, seeds 5000-5299)
F2: eps = 0.02, 0.05 for OPT/sum, UNI/share, UNI/sum, SUM/sum. F3: AL penalty x 0.1 and x 10 for OPT/sum, UNI/sum, SUM/sum. Question: do the signs of P2-P4 depend on budget or penalty?

The first study (soft penalties, no filter, controller of commit 6f05e47) is archived in `soft_penalty_study` with its own protocol and data. Its flights are not mixed with these.

## F4 `f4_long` (written after F1-F3 were analysed, before F4 was flown)
F1 showed P1 and P2 large and P3 near zero; nearly all lost flights are timeouts. Open question: is UNI/share only slower, or does it stay stuck?
New seeds 6000-6299, both scenes, OPT/sum, UNI/share, UNI/sum, time limit 110 s (fixed) and 120 s (random), twice the limit of F1. Two readings of the same flights:
(a) arrivals within the limit of F1 (a replication of P1-P3 on new seeds), (b) arrivals within the doubled limit.
Prediction: P1 and P2 stay > 0 at the doubled limit but shrink; P3 stays within +-5 points. Intervals and tests as in F1; Holm over the six contrasts of each reading.

## Verdicts, F1-F3
* P1: +14.5 [10.3,18.7] fixed, +19.0 [15.5,22.7] random; both Holm p < 0.001. Prediction met.
* P2: +14.7 [10.3,18.7], +21.3 [17.5,25.2]; both Holm p < 0.001. Prediction met.
* P3: -0.2 [-3.7,3.3], -2.3 [-5.3,0.5]. Contains 0 in both scenes. By the reading rule the released advantage is attributed to the acceptance test.
* P4: 90 % CI [-1.5,4.2] and [-2.0,2.7], inside +-5. Equivalent, as predicted, at eps = 0.10 and the released penalty.
* Collisions: all eight Holm p = 1.
* Emergency ticks UNI/OPT: 3.91 and 4.25 between the released modes; 0.40 and 0.31 under the sum test. The prediction (below 2) is met; the reversal was not predicted.
* F2/F3: signs of P1-P2 do not depend on the budget. P3 is -5.7 [-9.7,-2.0] at penalty x 0.1 and +1.0 [-2.3,4.7] at x 10. P4 is -6.0 [-10.3,-1.7] at eps = 0.02: SUM is not equivalent there.
* Not planned, seen in the data: OPT/sum has 8.0 points [3.7,12.0] fewer safe flights than OPT without filter on random maps.

## Verdicts, F4
* (a) limit of F1, new seeds: P1 +12.3 [7.0,18.0] fixed, +22.0 [16.7,27.3] random; P2 +10.7 [5.0,16.7], +22.3 [16.7,28.0]; P3 +1.7 [-3.3,6.7], -0.3 [-4.7,4.0]. F1 replicates.
* (b) doubled limit, random maps: P1 +17.0 [12.0,22.0], P2 +15.7 [10.7,21.0], P3 +1.3 [-2.0,4.7]. Prediction met.
* (b) doubled limit, fixed map: all three configurations arrive in about 99 %; P1 -0.3 [-1.7,0.7], P2 -0.3 [-1.3,0.7]. **Prediction failed**: on the fixed map the share test only delays the vehicle.
* Collisions: no significant difference in either reading.
