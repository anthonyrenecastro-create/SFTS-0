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
7. **Supervisor NaN gate bypass (SFTS-0.2 §3 finding).** NaN stored
   energy passed the supervisor because NaN comparisons are False.
   Reproduced by `tests/test_defects.py`, then fixed with explicit
   finiteness checks on all energy/timing quantities, negative-energy
   rejection, and nonmonotonic-timestamp rejection.
8. **Fixed-gain CRP ignored kmax (SFTS-0.2 §3 finding).** `fixed3` /
   `fixed20` in `sfts0/crp.py` returned their nominal gains even when
   kmax was lower. Reproduced by test, fixed (gains clipped to kmax,
   max gain used now reported by the runner).
9. **Field-matter preload artifacts (found during E01 review).** The
   first field-matter configuration started with a stressed internal
   spring and a support-preloaded reaction body, producing a ~0.1 m
   transient unrelated to the drive. Fixed (spring about r0;
   equilibrium initial placement); E01 response is now the drive-scale
   0.33 mm. A displacement metric that read absolute position instead
   of deviation-from-equilibrium was corrected in the same pass.
10. **E14 capacity rejection.** At 20 W peak the starter budget's
    default 2 J usable capacity rejects the pulse by design; the
    sweep declares a 10 J capacity explicitly.
11. **E18 holdout OUTSIDE frozen tolerance.** With the corrected
    drive-scale metric, the frozen holdout perturbation (1e-4 m/s)
    produces a 38% relative deviation vs the frozen 25% band. The
    frozen parameters were NOT loosened after the fact; E18 is
    recorded as a fail with this analysis, and the tolerance/
    perturbation pairing is flagged as a protocol-design defect for
    the next revision.
12. **E18 protocol revision v0.3 (operator decision, 2026-12-07).**
    A diagnostic sweep (2026-12-06, outside the repo) showed the
    deviation scales linearly with the perturbation sigma (37.9% at
    the frozen 1e-4, 2.4% at 1e-5), i.e. the engine is reproducible
    and the v0.2 test was miscalibrated. Two revisions were offered:
    (a) sigma 1e-5 with the 25% tolerance kept, (b) sigma unchanged
    with the tolerance widened to 50%. The operator chose (b). The
    v0.3 protocol therefore re-evaluates E18 on IDENTICAL data (same
    seed, same sigma; holdout peak identical to machine precision)
    against the 50% band: deviation 0.3793, WITHIN tolerance.
    Recorded plainly: the wider band is a weaker test — a genuine
    reproducibility break smaller than ~50% would now pass. The v0.2
    protocol, its hash, and its E18 FAIL remain on record above.
