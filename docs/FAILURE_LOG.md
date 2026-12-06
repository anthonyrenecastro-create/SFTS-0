# Failure log (preserved, per directive)

1. **Missing starter (2026-12-05 22:37–22:50 CST).** The first upload
   set contained no `sfts0/` starter package, although the master
   prompt presupposes one. With the user's explicit choice, a
   reconstruction was authored as Milestone 0 and the engine was built
   on it. When the genuine starter arrived (22:50), the reconstruction
   was superseded: the genuine starter was verified (9/9 tests; six
   cases reproduce its deposited report exactly) and preserved
   verbatim, the reconstruction's starter files were removed from the
   repository, and the engine modules were adapted to the genuine
   plant. No result from the reconstruction is cited as a baseline.
2. **First-authored starter plant had two ledger bugs** (caught by its
   own tests before any push of results): damping applied against the
   inertial frame instead of the platform, and dashpot reactions
   omitted from the platform force — momentum drift ~4e-4 instead of
   machine precision. Fixed and re-verified (~1e-17) before the design
   was superseded by item 1.
3. **WFB quadrature axis bug** (first engine test run): trapezoid
   reduction used axes 0,1,2 on successively reduced arrays. Fixed to
   successive axis-0 reductions; a smooth-field grid-convergence test
   now guards it.
4. **CRP PID state-slice off-by-one** (`y[6:9]` for an 8-element state;
   the integral lives at `y[5:8]`). It crashed the first G2 run — the
   failure was surfaced, fixed, a PID regression test added, and G2
   rerun to completion. The dashboard CRP view had not exercised the
   PID branch, which is why the view tests missed it.
5. **G2 verdict is a FAIL against the proposed threshold** (not a code
   failure — a result): adaptive CRP does not beat fixed gain k=3 on
   held-out Lorenz starts (paired median improvement -0.65, CI
   includes 0), although it beats PID decisively and is feasible at
   cap with zero sampled violations. Recorded in results/gates/g2.json.
6. **In-plant certificate violations:** under the starter plant's caps,
   both fixed (542) and adaptive (518) control show sampled Lyapunov
   certificate violations out of 801 samples. The starter's adaptive
   case is therefore NOT qualified, exactly as the directive warned.
   Recorded in results/gates/g1.json.
