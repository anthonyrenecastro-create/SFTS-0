# SFTS-0.2 — Coupled Field Interaction & Metrology Engine

**SIMULATION ONLY.** Ground-based, uncrewed, low-energy simulation and
measurement-research phase of SFTS v3.0. This is not the 4 GW
spacecraft, not a portal, and not a demonstrated transport mechanism.
The engine asks one question with discipline: can *measured* field
interactions exceed well-calibrated ordinary local-coupling
predictions — with intact-sample identity, energy and momentum
closure, and independent replication as the standard? Standard local
physics is the reference plant. No target distances or transit times
are outputs of this code.

## What is here

- **Preserved starter** (`sfts0/model.py`, `sfts0/pulse.py`,
  `sfts0/__main__.py`, `tests/test_model.py`) — the supplied reference
  plant and CQEB budget calculator, verbatim. Verified on receipt:
  9/9 tests pass; a fresh run reproduces the starter's deposited
  `results/report.json` exactly (all six cases). Deposited outputs are
  kept under `results/deposited/`; the fresh rerun is
  `results/new_run/`.
- **Engine modules** built around the starter: `plant` (extended
  conventional-effects studies: heating, EM attraction path, seeded
  noise — every added force ledgered), `wfb` (full spatial six-term
  h(u) and B_ijk diagnostic; diagnostic only, never a force),
  `ust_hrm` (connected-sum surfaces g = 0, 1, 5, 12; Hodge L0/L1/L2;
  Betti (1, 2g, 1) verified), `ift` (ten bounded reaction-diffusion
  fields, archive-exact reactions), `qagle` (effective order parameter,
  separate ledger, gauge-invariance check), `crp` (Lorenz benchmark
  control comparison under matched caps), `cqeb` (virtual bank over
  the starter budget), `metrology` (synthetic vs measurement-record
  labeling; CoM checks flagged ALGEBRAIC when reconstructed),
  `supervisor` (SAFE→…→SAFE state machine with latched abort).
- **Dashboard** (`dashboard/app.py`, Streamlit): eight views, every
  number from a live engine run. `streamlit run dashboard/app.py`.
- **References** (`references/`): the starter's seven source documents
  with `SHA256SUMS.txt` (verified 7/7).

## Gates (all results in `results/gates/`)

| Gate | Result |
| --- | --- |
| G0 mathematical & numerical integrity | **PASS** — 60 tests; energy residual 4e-15 J (starter) / 1.4e-13 J (field-matter); momentum 2.7e-18 (independently evolved); diagnostic motion delta exactly 0 |
| G1 conventional recovery | Demonstrated — hypothetical off ⇒ conventional exactly (bit-identical); **in-plant controllers NOT qualified** (sampled certificate violations 542 / 518 of 801 under the 1 mN cap; reported infeasible-at-cap) |
| G2 control qualification | **FAIL (both protocols)** — archived DOP853 benchmark retained; revised E11 protocol: adaptive2 median 1.2e-07 vs fixed3 3.1e-14. Adaptive does not beat the strongest matched conventional comparator |
| G3 physical validation | DISABLED — no physical evidence exists in this repository |
| G4/G5 | DISABLED |

SFTS-0.2 additions: `coupled_field` (WFB three modes, UST observable
projection, coarse-graining), `field_matter` (independent two-body
engine, F = −∇U, declared hypothetical potential with exact
conventional limit), CRP 0.2 (feasibility-flagged adaptive, anti-windup
PID, noise/delay modeling, Benettin exponents, selective spectral
damping), CQEB thermal/balance tracking, the theoretical scaling
calculator (`sfts_scaling`, read-only), metrology 0.2 (series metrics,
phase coherence, bootstrap CIs, commitment-blinded analysis,
multi-channel sensor systematics), and the E01–E18 campaign under a
frozen protocol hash (`python -m sfts0.cli campaign`; **E18 holdout
fell OUTSIDE the v0.2 frozen tolerance — recorded as a fail. Protocol
revision v0.3 (operator decision 2026-12-07) widened the E18 band to
50% with sigma and seed unchanged: the identical holdout data
(deviation 0.3793) is WITHIN the v0.3 tolerance; the v0.2 FAIL and
its hash remain on record, and the wider band is a weaker test**). Reports: `docs/reports/`; equations:
`docs/EQUATION_REGISTRY.md`.

## Run

```
pip install -r requirements.txt
python -m unittest discover -s tests -v     # 60 tests
python -m sfts0.cli campaign                # E01-E18 campaign
python -m sfts0.cli gates                   # G0/G1/G2 artifacts
python -m sfts0 --out results/new_run       # the six baseline cases
streamlit run dashboard/app.py              # research dashboard
```

## Implemented / tested / source-reported / proposed / absent

| Category | Items |
| --- | --- |
| Implemented & tested | Preserved plant + budget; extended plant ledgers; WFB (lumped + spatial); UST topology/spectral; IFT fields; QAGLE run + gauge check; CRP comparators; CQEB bank; metrology; supervisor; G0/G1/G2 runners; dashboard (all 8 views exercised headlessly) |
| Implemented, not fully tested | Metric-aware Hodge weighting (combinatorial baseline is the tested path); ProtoAGI-style research agent (not implemented — posture only) |
| Source-reported (verified by rerun) | CRP v2.0 archive results; reproducibility supplement benchmark + topology results |
| Proposed | G2 threshold (the directive's own proposal); metric Hodge calibration |
| Physical evidence | **Absent.** No measurement records have been supplied; no novel effect is claimed |

See `docs/INTAKE.md`, `docs/CROSSWALK.md`, `docs/FAILURE_LOG.md`,
`docs/PROTOCOL.md`, and the preserved `MASTER_PROMPT.md`.
Licensing is unchanged from the deposited sources; nothing here
relicenses them.
