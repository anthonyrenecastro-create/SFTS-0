# Math-to-code crosswalk

| Source concept | Code | Notes |
| --- | --- | --- |
| Reference plant (payload/reaction/oscillator, Gaussian coupling k(r)=k0 exp(-r²/2L²), coupling force -k'(r) q1 q2) | `sfts0/model.py` (preserved starter) | Conventional local coupling only |
| In-plant CRP control (Lyapunov P from continuous Lyapunov eq., required gain, force/gain caps, certificate residual) | `sfts0/model.py` `Plant.control` (preserved) | Sampled violations REPORTED (see results/gates/g1.json) |
| WFB lumped surrogate h(u), six terms, coefficients (1, .05, .05, .01, .02, phase .2) | `sfts0/model.py` `hybridization` (preserved) | Typed as a lumped classical surrogate; never evaluated in the dynamics |
| WFB full spatial h(u), T_ijk(r,t)=A sin(k·r-Ωt+φ), B_ijk=E0 ρ0 ∫T h dV | `sfts0/wfb.py` | Diagnostic only; docx coefficients (χ=.05, χ7=.05, λ=.05) — differs from the lumped surrogate's, deliberately kept separate |
| UST surface, incidence d0/d1, L0=d0d0ᵀ, L1=d0ᵀd0+d1d1ᵀ, Betti (1,2g,1), spectral filter exp(-ℓ²L), harmonic projection | `sfts0/ust_hrm.py` | Connected-sum construction reproduced from the verified archive; combinatorial Laplacian = regression baseline |
| IFT ten fields, φ̇=-P_i(L0)φ+f_i+s_i+B_i u, archive reaction functions and spectral coefficients | `sfts0/ift.py` | Reduced spectral model; NOT ten measured forces |
| QAGLE order parameter, ρ(λ)=.12+.1λ, drift .3w-.8|w|²w+v, v=.15 tanh(x_Architect) | `sfts0/qagle.py` | Effective field; SEPARATE ledger; gauge invariance checked on the covariant Dirichlet energy |
| CRP Lorenz benchmark (σ=10, ρ=28, β=8/3), required-gain law, V=½eᵀPe certificate | `sfts0/crp.py` | Archive-verified plant; PID/fixed/adaptive comparators under matched caps |
| CQEB budget E_del=P_peak·τ, sequential recharge+duration+cooling cycle, capacity rejection | `sfts0/pulse.py` (preserved) + `sfts0/cqeb.py` | Virtual example values only |
| Metrology kinds (SYNTHETIC / MEASUREMENT_RECORD / PREDICTION), CoM ALGEBRAIC vs INDEPENDENT | `sfts0/metrology.py` | Starter plant's momentum is algebraic reconstruction (its own comment says so) |
| Supervisor SAFE→PREPARE→ARM→TEST→MEASURE→COOL→SAFE, abort latch | `sfts0/supervisor.py` | Guards virtual actuation only |
| Heating, EM attraction path, seeded noise (extended plant studies) | `sfts0/plant.py` | Subclass of the preserved plant; every added force ledgered |

## SFTS-0.2 additions

| Concept | Code | Notes |
| --- | --- | --- |
| Coupled layers (WFB modes, IFT, QAGLE, UST projection/coarse-graining) | `sfts0/coupled_field.py` | Three WFB modes explicitly separated; ledgers never combined |
| Field-matter engine (independent bodies, F=-∇U, declared hypothetical potential) | `sfts0/field_matter.py` | Momentum independently evolved; support impulse closes the ledger |
| CRP 0.2 (feasibility-flagged adaptive2, anti-windup PID, noise/delay RK4 runner, Benettin, selective damping, sensitivity) | `sfts0/crp.py` (appended; originals unchanged) | Archived G2 stays reproducible |
| CQEB thermal/repetition/balance | `sfts0/cqeb.py` | Over the preserved starter budget |
| Scaling calculator (theoretical, read-only) | `sfts0/sfts_scaling.py` | Imports nothing from the engine |
| Metrology 0.2 (series metrics, phase coherence, bootstrap CI, blinding with commitment, multi-channel sensor) | `sfts0/metrology.py` | Systematics reported separately from random uncertainty |
| Campaign E01–E18 with frozen protocol hash | `sfts0/campaign.py`, `sfts0/cli.py` | `python -m sfts0.cli campaign` |
