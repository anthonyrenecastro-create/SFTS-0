# SFTS-0 | Stellar Field Transit Research Laboratory

Axiom Zeta Innovations - numerical starter for SFTS v3.0, prepared for MUSE/Evie. **Simulation only. No physical transport mechanism or hardware control is implemented.**

## Run locally (Python 3.10+)

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m sfts0 --out results/new_run
```

Windows PowerShell and Linux/macOS use the same commands with the appropriate Python interpreter. The CLI produces per-case CSV, JSON and a displacement plot. `results/` includes the delivered run, test log and version snapshot. Give MUSE the whole ZIP plus `MASTER_PROMPT.md`.

## Implemented model

The conventional reference plant has two internal classical oscillators q1, q2 (m), a payload/reaction pair with relative separation r (m), and reduced mass mu. The potential is

```
U = 1/2 k1 q1^2 + 1/2 k2 q2^2 + k(r) q1 q2 + 1/2 kr (r-r0)^2
k(r) = k0 exp[-r^2/(2 L^2)]
F_c = -dk/dr q1 q2
```

The conjugate coupling forces come from the same potential. Each relative force has an equal/opposite reaction. The internal drive does work on q1 and has no net center-of-mass force by model assumption. This is an idealized mechanical analog, not a physical RF/plasma calibration. The energy balance includes oscillator/relative kinetic energy, all potential terms, signed drive/control work and positive damping dissipation. Positive actuator work is mechanical work, not measured electrical input. The momentum output is reconstructed algebraically (not independent metrology). The state-space controller uses normalized target errors and a positive Lyapunov metric from the stable unforced relative plant; gain and force are capped, and sampled certificate violations are logged, not concealed. It suppresses displacement around r0, not propulsion. No continuous-time certificate or improvement is asserted.

The WFB functional uses dimensionless lumped classical quadratures u_i = (q_i + i v_i/omega_i)/q_scale. Its six-term h and sinusoidal weighting are **diagnostics only**, not a spatial integral with measured SI scale or a quantum wavefunction. Toggling it cannot change the plant. CQEB is a separate virtual sequential energy-budget calculator (not connected to the analog plant or real power equipment). The full IFT, QAGLE, Hodge/HRM, physical sensors, delay/noise models, PID comparison, blinded held-out qualification, supervisor and GUI are specified for MUSE in MASTER_PROMPT.md and are not implemented in this starter.

## Delivered validation

Nine unit/regression tests pass. Six example cases execute at the same 8 s horizon. The ordinary coupling baseline produces micrometer-scale relative movement with recoil. The zero-coupling null produces no relative displacement, and disabling the WFB diagnostic leaves the trajectory identical. The adaptive controller remains **unqualified**: sampled Lyapunov inequalities fail in this example. Do not interpret simulated motion as unexplained transport, and do not interpret ledger closure as empirical conservation evidence.

## Source hierarchy

`references/` contains the SFTS v3.0 paper and the six files used in the v2.0 technical revision. The current formalized models supersede legacy schematic equations. The archives are supplied for MUSE's source review and subsequent controlled reproduction; they have not been reexecuted in this starter. No external services or hardware connections are made by this code.
