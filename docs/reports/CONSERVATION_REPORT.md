# Energy & momentum conservation report — SFTS-0.2 (SIMULATED)

All values from executed runs in this repository
(`results/gates/`, `results/campaign/campaign.json`).

| System | Energy residual (max) | Momentum residual (max) | Method |
| --- | ---: | ---: | --- |
| Preserved starter plant | 4.0e-15 J | 1.1e-22 (ALGEBRAIC reconstruction, labeled) | Starter ledgers |
| Extended plant (noise + EM) | < 1e-6 J (test bound) | exact by internal-force construction | Subclass ledgers |
| Field-matter engine (conventional) | 1.4e-13 J | 2.7e-18 | Independent evolution; support impulse integrated |
| Field-matter + hypothetical potential (E17, 1 µJ) | 7.8e-10 J | < 1e-8 | Includes the explicit ∂U/∂t field-power channel |
| IFT ten fields | < 1e-4 (test bound) | n/a | Storage vs independently evaluated source/dissipation fluxes |
| QAGLE | < 1e-3 (test bound) | n/a | Separate ledger (never combined with IFT) |
| CQEB bank | 0.0 J balance residual | n/a | Independently tracked source/delivered/loss/stored totals |

Momentum in the field-matter engine is independently evolved for both
bodies; the only external channel (support) is integrated, and the
ledger closes against it (E15 PASS). The starter plant's momentum
remains an algebraic reconstruction and is labeled as such everywhere
it appears.
