# Mathematical verification report — SFTS-0.2 (SIMULATED)

- Equation registry: `docs/EQUATION_REGISTRY.md` (15 traced equations).
- Archive verification: CRP v2.0 manifest 46/46 SHA-256; starter
  SHA256SUMS 7/7; reproducibility supplement rerun matched recorded
  results on all compared quantities; starter deposited report
  reproduced exactly (six cases, pulse budget).
- Analytic limits verified by test: WFB vacuum limit (B = 0),
  common-phase invariance of h(u), zero-coupling nulls (starter +
  field-matter), free-motion momentum conservation, gradient identity
  for the hypothetical potential (finite-difference, 1e-10), gauge
  invariance of the QAGLE covariant energy (1e-8), topology invariants
  for g ∈ {0, 1, 5, 12} (boundary-of-boundary 0, Betti (1, 2g, 1),
  Euler 2−2g, single-circle links), selective damping preserves the
  harmonic component exactly.
- Solver convergence: starter refinement deviation 6e-17; RK4 vs
  DOP853 controller runners agree at solver resolution on the clean
  case; WFB quadrature converges under grid refinement (smooth-field
  test); IFT mode-count sensitivity recorded in E07.
- Defect regressions: `tests/test_defects.py` reproduces and pins the
  §3 defects (supervisor NaN bypass, fixed-gain cap violation) plus
  energy/timestamp validation.
- Test totals at delivery: 60 tests, all passing (see README).
