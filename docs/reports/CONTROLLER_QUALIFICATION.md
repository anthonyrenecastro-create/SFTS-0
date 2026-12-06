# Controller qualification report — SFTS-0.2 (SIMULATED)

## Archived G2 (original protocol, DOP853) — RETAINED, FAIL
Adaptive CRP vs fixed gain on 24 held-out Lorenz starts: paired median
improvement vs PID +100% (CI excludes 0), vs fixed3 −0.65 (CI includes
0). Verdict: FAIL against the preregistered superiority criterion.
Adaptive: feasible at cap on all starts, zero sampled violations.

## Revised protocol (E11, RK4, feasibility-flagged) — FAIL, separately reported
Median final errors over 12 held-out starts (seed 777, kmax 20):
open 16.8 · pid_aw 0.062 · fixed3 3.1e-14 · fixed20 1.5e-14 ·
adaptive2 1.2e-07. Adaptive does NOT beat the strongest matched
conventional comparator (fixed gain). Sampled certificate violations:
adaptive2 0, fixed 0, pid_aw 42,103, open 31,256. Adaptive2 reported
zero infeasible runs at kmax 20; at kmax 0.1 it correctly reports
INFEASIBLE (3,820 infeasible samples on the probe start) instead of
silently clipping.

## In-plant CRP (preserved starter plant) — NOT QUALIFIED
Under the starter's 1 mN force cap, sampled Lyapunov certificate
violations: fixed 542 / adaptive 518 of 801 samples (8 s cases);
270 / 246 of 401 (4 s campaign window). The required control authority
exceeds the configured cap; per directive this is reported as
infeasible-at-cap, not as stability.

## Conclusion
No controller in this repository is qualified as superior. CRP
adaptive control is feasible and certificate-clean on the Lorenz
benchmark at adequate caps, but plain fixed gain is at least as good
there; in the resonator plant the configured authority is insufficient
for the certificate. Both statements are results, not defects to hide.
