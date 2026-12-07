# Experimental protocol (versioned, v0.1)

- All runs are SIMULATION ONLY. Observables and tolerances for G0/G1
  are fixed by the preserved starter's tests and configs; G2's
  threshold is the directive's proposed one (paired median improvement
  >= 10%, 95% paired bootstrap CI excluding zero, feasibility at cap,
  violations reported in full).
- Analysis labels are blinded in `g1_comparisons` / `g2` outputs; the
  unblinding map is stored separately in the same artifact.
- Held-out discipline: G2 starts are drawn from seed 2026, disjoint
  from the archive's six recorded starts.
- G3 may only consume independently supplied measurement records via
  `sfts0.metrology.import_record_csv`; no simulation output may be
  presented as a G3 result. Independent blinded replication is required
  before any residual claim. No human or animal experiments.
- G4/G5 are disabled.

## Revision v0.3 (2026-12-07)
E18 only: holdout tolerance 0.25 → 0.50, perturbation sigma (1e-4) and
holdout seed (31337) unchanged, per operator decision after the
2026-12-06 diagnostic sweep. New frozen hash in
`results/campaign/e18_v03.json`; the v0.2 record is retained.
