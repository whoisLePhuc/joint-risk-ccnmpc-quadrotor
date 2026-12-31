# Prior work on choosing and keeping a passage (search of 2026-12-31)

**Result: the mechanism of the committed guidance G is not new.** It must not be claimed as a contribution by itself.

| Source | What it does | Relation to G | Checked in |
|---|---|---|---|
| teb_local_planner 0.7.3 (2018), Roesmann et al. | `switching_blocking_period`: no switch to another homotopy class before a time has passed; also `selection_cost_hysteresis` | practically the 4 s hold | changelog and parameter file |
| ROS move_base | `oscillation_timeout`, `oscillation_distance` (default 0.5 m): recovery when the robot does not move far enough in a time | close to "less than 0.5 m progress, then act" | parameter file |
| de Groot et al., T-RO 2025, arXiv:2401.06021, eq. (12) | runs several homotopy classes in parallel; cost of the previously selected one is multiplied by c in [0,1] | same purpose, by cost instead of time; names "indecisive behavior" | full text |
| MM-MPC (Lee 2026), as described in SideNet-MPC, arXiv:2610.16326 | keeps the previous side unless another one is clearly cheaper | same purpose, by cost | full text of the second paper only |
| Mavrogiannis et al., arXiv:2109.05084 | MPC cost that penalises changing the passing side of a person | same purpose, by cost | full text |
| arXiv:2304.10598 (hybrid feedback) | hysteresis; leaves avoidance mode only after getting closer to the target; keeps the direction | progress condition, with proofs | full text |
| SCU-T-MPC, Ye 2026, doi:10.1049/csy2.70051 | chance constraints with topological guidance against freezing | closest in setting | search excerpt only: read it before writing |

Not found: a study that measures, inside one chance-constrained NMPC with a safety filter, how much each part (allocation, filter test, side commitment) contributes. Not finding it is no proof that it does not exist.

In our pilot a stronger soft memory of the lane had no visible effect (59-64 of 80 safe flights) while a timed hold had one. This hints at a difference between soft and timed commitment, but it is
exploration, and our soft memory is not the rule of de Groot et al.
