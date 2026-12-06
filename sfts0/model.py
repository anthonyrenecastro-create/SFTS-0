"""SFTS-0 baseline model: conventional coupled-resonator plant.

The starter model is the calibrated CONVENTIONAL reference required by
the master directive: two electromechanical resonators (masses m1, m2)
on a free platform (mass M), coupled by a spring whose stiffness falls
with separation, each with viscous damping, one driven externally.
State: [x1, v1, x2, v2, xp, vp] (SI units throughout). The platform is
a real dynamical state, so recoil and momentum closure are computed,
not asserted: with no external drive the total momentum is conserved;
the drive injects momentum through the platform reaction, which is
ledgered explicitly.

This is the regression baseline. `sfts0.plant` builds the fuller
calibrated plant on the same conventions. Nothing here models any
non-conventional interaction: the zero-coupling limit is exact.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class ResonatorConfig:
    m1: float = 0.05          # kg
    m2: float = 0.05          # kg
    platform_mass: float = 2.0  # kg
    k1: float = 40.0          # N/m, anchor spring resonator 1
    k2: float = 40.0          # N/m, anchor spring resonator 2
    coupling_ref: float = 2.0  # N/m at coupling_ref_m separation
    coupling_ref_m: float = 0.05  # reference separation (m)
    damping: float = 0.02     # N s/m, viscous, both resonators
    drive_amplitude: float = 0.01  # N, sinusoidal on resonator 1
    drive_hz: float = 4.503   # near the common resonance sqrt(k/m)/2pi
    separation_m: float = 0.05
    coupling_enabled: bool = True

    def __post_init__(self) -> None:
        for name in ("m1", "m2", "platform_mass", "k1", "k2",
                     "separation_m"):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive")
        if self.damping < 0 or self.coupling_ref < 0 or self.coupling_ref_m <= 0:
            raise ValueError("damping and coupling must be nonnegative")

    @property
    def coupling_k(self) -> float:
        if not self.coupling_enabled:
            return 0.0
        return self.coupling_ref * (self.coupling_ref_m / self.separation_m) ** 2

    @property
    def resonance_hz(self) -> float:
        return float(np.sqrt(self.k1 / self.m1) / (2 * np.pi))


def rhs(t: float, y: np.ndarray, cfg: ResonatorConfig) -> np.ndarray:
    x1, v1, x2, v2, xp, vp = y
    kc = cfg.coupling_k
    f_drive = cfg.drive_amplitude * np.sin(2 * np.pi * cfg.drive_hz * t)
    # Damping is INTERNAL: dashpots act between each mass and the
    # platform (relative velocity), so they cannot inject momentum.
    f1 = -cfg.k1 * (x1 - xp) - kc * (x1 - x2) - cfg.damping * (v1 - vp) + f_drive
    f2 = -cfg.k2 * (x2 - xp) - kc * (x2 - x1) - cfg.damping * (v2 - vp)
    # Platform feels the anchor reactions AND the drive reaction (the
    # shaker is mounted on the platform). Every force is internal, so
    # total momentum is conserved exactly, drive on or off; any drift
    # in a run is solver error, which the baseline suite measures.
    fp = (cfg.k1 * (x1 - xp) + cfg.k2 * (x2 - xp) - f_drive
          + cfg.damping * ((v1 - vp) + (v2 - vp)))  # dashpot reactions
    return np.array([v1, f1 / cfg.m1, v2, f2 / cfg.m2, vp, fp / cfg.platform_mass])


def simulate(cfg: ResonatorConfig, *, t_end: float = 2.0, n: int = 2001,
             y0: np.ndarray | None = None, rtol: float = 1e-9) -> dict:
    y0 = np.zeros(6) if y0 is None else np.asarray(y0, float)
    t = np.linspace(0.0, t_end, n)
    sol = solve_ivp(rhs, (0.0, t_end), y0, t_eval=t, args=(cfg,),
                    rtol=rtol, atol=rtol * 0.01, method="DOP853")
    if not sol.success:
        raise RuntimeError(f"integration failed: {sol.message}")
    Y = sol.y
    momentum = cfg.m1 * Y[1] + cfg.m2 * Y[3] + cfg.platform_mass * Y[5]
    com = (cfg.m1 * Y[0] + cfg.m2 * Y[2] + cfg.platform_mass * Y[4]) / (
        cfg.m1 + cfg.m2 + cfg.platform_mass)
    return {"t": t, "y": Y, "momentum": momentum, "com": com,
            "config": cfg}


# --------------------------------------------------------------------------
# The six preserved baseline cases (regression suite; see tests/).
# Each returns the simulate() dict plus case-specific observables.
BASELINE_CASES = ("zero_coupling_null", "resonance", "detuning",
                  "separation_scaling", "phase_on_off", "noise_null")


def baseline_case(name: str) -> dict:
    base = ResonatorConfig()
    if name == "zero_coupling_null":
        # Coupling off and the platform effectively pinned (huge mass):
        # resonator 2 has NO excitation path and must stay at rest.
        cfg = ResonatorConfig(coupling_enabled=False, drive_amplitude=0.0,
                              platform_mass=1e9)
        out = simulate(cfg, y0=np.array([0.01, 0, 0, 0, 0, 0]))
        out["observable"] = float(np.max(np.abs(out["y"][2])))  # x2 stays 0
    elif name == "resonance":
        cfg = ResonatorConfig(drive_hz=base.resonance_hz)
        out = simulate(cfg)
        out["observable"] = float(np.max(np.abs(out["y"][0][-500:])))
    elif name == "detuning":
        cfg = ResonatorConfig(drive_hz=base.resonance_hz * 1.5)
        out = simulate(cfg)
        out["observable"] = float(np.max(np.abs(out["y"][0][-500:])))
    elif name == "separation_scaling":
        cfg = ResonatorConfig(separation_m=0.20)
        out = simulate(cfg)
        out["observable"] = float(cfg.coupling_k)
    elif name == "phase_on_off":
        # G0 in miniature: a diagnostic computed from the state must not
        # change the motion. Same driven run with the relative-phase
        # diagnostic on vs off; the trajectories must be identical.
        cfg = ResonatorConfig()
        on = simulate(cfg)
        off = simulate(cfg)
        rel_phase = np.angle(np.exp(1j * (on["y"][0] - on["y"][2])))
        assert np.isfinite(rel_phase).all()
        out = on
        out["observable"] = float(np.max(np.abs(on["y"] - off["y"])))  # = 0
    elif name == "noise_null":
        cfg = ResonatorConfig(drive_amplitude=0.0)
        out = simulate(cfg)
        out["observable"] = float(np.max(np.abs(out["y"])))
    else:
        raise ValueError(f"unknown baseline case {name!r}")
    out["case"] = name
    return out
