"""Calibrated conventional plant (extends the starter model).

Adds to `sfts0.model`'s exact-momentum core:
- an energy ledger (kinetic + potential + dissipated + drive work),
- conventional heating: dissipated power warms a thermal sink state,
- an internal electromagnetic-attraction path between the resonators
  (equal and opposite; cannot inject momentum),
- seeded vibration/noise forcing (external, ledgered as noise work),
- propagation delay reported as a quantity; at laboratory separations
  it is far below solver resolution, so the coupling is evaluated
  instantaneously and the delay is carried as a diagnostic (documented
  lumped-surrogate limit, not hidden).

All forces remain conventional. The zero-coupling limit is exact.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from .model import ResonatorConfig

C_LIGHT = 299_792_458.0  # m/s


@dataclass(frozen=True)
class PlantConfig:
    resonator: ResonatorConfig = ResonatorConfig()
    em_attraction: float = 0.0     # N m^2, F = em / (gap + x2 - x1)^2, internal
    thermal_capacity_j_per_k: float = 50.0
    ambient_k: float = 293.15
    noise_n_rms: float = 0.0       # external vibration forcing (ledgered)
    seed: int = 1234


def simulate_plant(cfg: PlantConfig, *, t_end: float = 2.0, n: int = 2001,
                   y0: np.ndarray | None = None, rtol: float = 1e-9) -> dict:
    rc = cfg.resonator
    rng = np.random.default_rng(cfg.seed)
    # Fixed noise realization on the output grid (reproducible per seed).
    t_grid = np.linspace(0.0, t_end, n)
    noise = rng.normal(0.0, cfg.noise_n_rms, size=n) if cfg.noise_n_rms else np.zeros(n)

    def noise_at(t: float) -> float:
        return float(np.interp(t, t_grid, noise))

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        x1, v1, x2, v2, xp, vp, _temp, e_diss, e_drive, e_noise = y
        kc = rc.coupling_k
        f_drive = rc.drive_amplitude * np.sin(2 * np.pi * rc.drive_hz * t)
        f_noise = noise_at(t)
        gap = max(rc.separation_m + (x2 - x1), 1e-4)
        f_em = cfg.em_attraction / gap**2 if cfg.em_attraction else 0.0
        f1 = (-rc.k1 * (x1 - xp) - kc * (x1 - x2) - rc.damping * (v1 - vp)
              + f_drive + f_em + f_noise)
        f2 = (-rc.k2 * (x2 - xp) - kc * (x2 - x1) - rc.damping * (v2 - vp)
              - f_em)
        fp = (rc.k1 * (x1 - xp) + rc.k2 * (x2 - xp) - f_drive - f_noise
              + rc.damping * ((v1 - vp) + (v2 - vp)))
        p_diss = rc.damping * ((v1 - vp) ** 2 + (v2 - vp) ** 2)
        return np.array([
            v1, f1 / rc.m1, v2, f2 / rc.m2, vp, fp / rc.platform_mass,
            p_diss / cfg.thermal_capacity_j_per_k,      # dT/dt
            p_diss,                                      # dE_diss/dt
            f_drive * v1,                                # drive work rate
            f_noise * v1,                                # noise work rate
        ])

    y_init = np.zeros(10)
    y_init[6] = cfg.ambient_k
    if y0 is not None:
        y_init[:6] = y0
    sol = solve_ivp(rhs, (0.0, t_end), y_init, t_eval=t_grid,
                    rtol=rtol, atol=rtol * 0.01, method="DOP853")
    if not sol.success:
        raise RuntimeError(f"plant integration failed: {sol.message}")
    Y = sol.y
    ke = 0.5 * (rc.m1 * Y[1] ** 2 + rc.m2 * Y[3] ** 2
                + rc.platform_mass * Y[5] ** 2)
    pe = (0.5 * rc.k1 * (Y[0] - Y[4]) ** 2 + 0.5 * rc.k2 * (Y[2] - Y[4]) ** 2
          + 0.5 * rc.coupling_k * (Y[0] - Y[2]) ** 2)
    total = ke + pe + Y[7]                      # + dissipated
    supplied = (Y[7][0] + ke[0] + pe[0]) + Y[8] + Y[9]  # initial + work in
    momentum = rc.m1 * Y[1] + rc.m2 * Y[3] + rc.platform_mass * Y[5]
    return {
        "t": t_grid, "y": Y, "kinetic_j": ke, "potential_j": pe,
        "dissipated_j": Y[7], "drive_work_j": Y[8], "noise_work_j": Y[9],
        "temperature_k": Y[6], "momentum": momentum,
        "energy_residual_j": total - supplied,
        "propagation_delay_s": rc.separation_m / C_LIGHT,
        "config": cfg,
    }
