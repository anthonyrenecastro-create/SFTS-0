# Intake record — SFTS-0 (2026-12-05, America/Chicago)

## Sources received
1. First upload set (22:37 CST): MASTER_PROMPT + seven reference files
   (CRP_Integrated_v0.1.zip, Chaos_Reduction_Algorithm_v2.0.zip,
   Chaos_Reduction_Process_Reproducibility.zip, QAGLE_Formalized_v1.1.pdf,
   Unified_Scale_Theory_PHC_Final.pdf, SFTS_Research_Edition_3_0.pdf,
   Wave_Form_Bridging_WT.docx). SHA-256 prefixes recorded at intake:
   eeb41cb8…, 1d710718…, add577f9…, 68582b53…, 01419ee1…, 418871ad…,
   2ecc9dc4….
2. The genuine starter, `SFTS-0_MUSE_Starter.zip`, received 22:50 CST
   (after Milestones 0–2 had been built on a reconstruction — see
   FAILURE_LOG.md). Its `references/SHA256SUMS.txt` verifies 7/7 from
   within `references/`.

## Verifications performed (all executed, none assumed)
- CRP v2.0 archive manifest: 46/46 files match SHA-256 and byte size.
- Reproducibility supplement rerun in this environment (Python 3.12.3,
  NumPy 2.5.5, SciPy 1.18.1 — the archive was recorded under Python
  3.13.5 / NumPy 2.3.5 / SciPy 1.17.0): `topology_check.py` invariants
  match the recorded topology results; `chaos_benchmark.py` reproduces
  the recorded results.json on every compared quantity (field-case
  balance residuals and harmonic drifts to all printed digits; Lorenz
  summary medians, violation counts, and the open-loop exponent 0.9288).
- Supplied starter: 9/9 unit tests pass in this environment; a fresh
  `python -m sfts0` run reproduces the starter's deposited
  `results/report.json` exactly (pulse budget identical; all six case
  metric sets identical within 1e-9).

## Baseline preservation
The starter's `sfts0/model.py`, `sfts0/pulse.py`, `sfts0/__main__.py`,
`sfts0/__init__.py` and `tests/test_model.py` are preserved VERBATIM.
Its deposited outputs are preserved under `results/deposited/`. A fresh
rerun lives under `results/new_run/`. Engine modules build around the
starter (subclassing / separate modules); the starter files were not
edited to accommodate new code.
