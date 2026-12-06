# SFTS-0 — Stellar Field Transit Research Laboratory

**SIMULATION ONLY.** Ground-based, uncrewed, low-energy simulation and
measurement-research phase of SFTS v3.0. This is not the 4 GW
spacecraft, not a portal, and not a demonstrated transport mechanism.
The engine determines whether *measured* field interactions can exceed
well-calibrated ordinary local coupling predictions — with intact-sample
identity, energy and momentum closure, and independent replication as
the acceptance standard. Standard local physics is the reference plant.

## Status

Milestone 0 (starter): conventional coupled-resonator baseline with
exact momentum closure, virtual pulse bookkeeping (CQEB primitives),
six preserved baseline cases as a regression suite.

## Run

```
python -m unittest discover -s tests -v     # regression suite
python -m sfts0 --out results/new_run       # six baseline cases + report
```

## References

`references/` holds the seven deposited source files (SFTS Research
Edition 3.0, Unified Scale Theory PHC, QAGLE Formalized v1.1, Wave Form
Bridging WT, CRP Integrated v0.1, Chaos Reduction Algorithm v2.0,
Chaos Reduction reproducibility supplement). Deposited results are
preserved as-is; a result is only claimed as rerun when it was executed
in this repository's environment and recorded as such.
