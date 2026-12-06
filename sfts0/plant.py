"""Extended conventional-effects studies on the PRESERVED reference plant.

`sfts0.model` (the supplied starter, verbatim) is the reference plant.
This module subclasses it — without modifying it — to ledger two more
conventional effects the directive requires the plant to account for:

- seeded vibration/noise forcing on the internal oscillator coordinate
  (external work, integrated and ledgered as its own channel), and
- an electromagnetic-attraction path between payload and reaction body
  modelled as a conservative 1/r potential on the separation
  coordinate (its work is integrated and ledgered; it is internal and
  cannot inject momentum into the reconstructed CoM).

Heating is exact one-way post-processing of the reference plant's own
dissipated-energy channel. Propagation delay at the reference
separation (0.05 m) is 1.7e-10 s — far below solver resolution — and is
reported as a diagnostic quantity, not integrated as a lag.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from .model import Config, Plant

C_LIGHT = 299_792_458.0


class ExtendedPlant(Plant):
    def __init__(self, c: Config, *, em_kappa: float = 0.0,
                 noise_n_rms: float = 0.0, seed: int = 1234):
        super().__init__(c)
        self.em_kappa = em_kappa          # N m^2 in F_em = -kappa / r^2
        self.noise_n_rms = noise_n_rms
        rng = np.random.default_rng(seed)
        self._t_grid = np.linspace(0.0, c.duration_s,
                                   int(np.ceil(c.duration_s / c.sample_dt_s)) + 1)
        self._noise = (rng.normal(0.0, noise_n_rms, size=len(self._t_grid))
                       if noise_n_rms else np.zeros(len(self._t_grid)))

    def _noise_at(self, t: float) -> float:
        return float(np.interp(t, self._t_grid, self._noise))

    def rhs(self, t, y):
        base = super().rhs(t, y[:10])
        r, vr = y[4], y[5]
        f_noise = self._noise_at(t)
        f_em = -self.em_kappa / r**2 if self.em_kappa else 0.0
        d = np.array(base, dtype=float)
        d[2] += f_noise / self.c.oscillator_kg     # noise accel on q1
        d[5] += f_em / self.mu                     # EM attraction on r
        return np.r_[d, f_noise * y[2], f_em * vr]  # + noise work, EM work

    def run(self):
        c = self.c
        ph = c.initial_phase_rad
        y0 = np.array([c.q_scale_m, c.q_scale_m * np.cos(ph), 0.0,
                       -self.w[1] * c.q_scale_m * np.sin(ph),
                       c.separation_m, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        times = self._t_grid
        sol = solve_ivp(self.rhs, (0, c.duration_s), y0, t_eval=times,
                        method="DOP853", rtol=c.rtol, atol=c.atol,
                        max_step=1 / (24 * max(c.f1_hz, c.f2_hz, c.drive_hz)))
        if not sol.success or not np.isfinite(sol.y).all():
            raise RuntimeError(sol.message)
        y = sol.y.T
        obs = np.array([self.observables(t, s) for t, s in zip(times, y)])
        E, fc, ftotal, ctrl, V, res, kreq, drive, loss, bridge = obs.T
        disp = y[:, 4] - c.separation_m
        mp, mr = c.payload_kg, c.reaction_kg
        xp = mr / (mp + mr) * disp
        ledger = (E - E[0] - y[:, 6] - y[:, 7] - y[:, 10] - y[:, 11]
                  + y[:, 8])
        output = dict(
            time_s=times, payload_displacement_m=xp, energy_j=E,
            drive_work_j=y[:, 6], control_work_j=y[:, 7],
            dissipated_j=y[:, 8], noise_work_j=y[:, 10],
            em_work_j=y[:, 11], energy_residual_j=ledger,
            wfb_diagnostic=bridge, lyapunov_v=V,
            certificate_residual=res, required_gain=kreq,
            control_force_n=ctrl)
        metrics = dict(
            max_energy_residual_j=float(np.max(np.abs(ledger))),
            peak_payload_displacement_m=float(np.max(np.abs(xp))),
            noise_work_total_j=float(y[-1, 10]),
            em_work_total_j=float(y[-1, 11]),
            certificate_violations_sampled=int(np.sum(res > 1e-10)),
            propagation_delay_s=c.separation_m / C_LIGHT,
            numerical_only=True)
        return output, metrics


def thermal_profile(output: dict, *, capacity_j_per_k: float = 50.0,
                    ambient_k: float = 293.15) -> np.ndarray:
    """Temperature from the plant's own dissipated-energy channel."""
    return ambient_k + np.asarray(output["dissipated_j"]) / capacity_j_per_k
