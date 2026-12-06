"""Field–matter interaction engine (SFTS-0.2 section 5) — the central
research component.

Two bodies (payload, reaction) with INDEPENDENTLY evolved positions,
velocities and momenta — momentum is never reconstructed from a
single relative coordinate here. Channels, all ledgered:

- internal spring/damping between the bodies (internal),
- an actuator acting BETWEEN the bodies (internal; work ledgered),
- a support spring/damper from the reaction body to ground
  (EXTERNAL: momentum exchanged with the support is integrated and
  the momentum ledger closes against it),
- an interaction potential U(r, t), r = x_p - x_r, with forces derived
  from its gradient, F = -dU/dr (payload) / +dU/dr (reaction):
    * conventional part: (1/2) k_c (r - r0)^2 — the calibrated
      conventional interaction;
    * hypothetical WFB-shaped part (DECLARED, never measured):
      U_hyp = -E_int * a * cos(k_w (r - r0) - Omega t + phi)
              * exp(-(r - r0)^2 / (2 L^2))
      E_int [J] is a hypothetical energy scale chosen by the analyst
      and swept in experiments; a in [-1, 1] is the bounded WFB
      alignment. E_int = 0 recovers the conventional model EXACTLY.
      No force is ever produced by multiplying a WFB diagnostic by an
      assumed force coefficient: the force is the gradient of this
      declared potential, and the time-dependent power channel
      dU/dt|_explicit is integrated into the energy ledger.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class FieldMatterConfig:
    payload_kg: float = 0.1
    reaction_kg: float = 1.0
    k_internal: float = 40.0        # N/m between bodies
    c_internal: float = 0.02        # N s/m between bodies
    k_support: float = 2.0          # N/m reaction body to ground
    c_support: float = 0.05         # N s/m
    k_conv: float = 0.4             # N/m conventional interaction
    r0_m: float = 0.05              # equilibrium separation
    drive_n: float = 0.003          # actuator amplitude (between bodies)
    drive_hz: float = 4.0
    # Hypothetical interaction (declared; zero = conventional model)
    e_int_j: float = 0.0            # HYPOTHETICAL energy scale [J]
    alignment: float = 0.0          # bounded WFB alignment [-1, 1]
    k_wave: float = 20.0            # 1/m, spatial shape of U_hyp
    omega: float = 0.0              # rad/s, temporal shape of U_hyp
    phase: float = 0.0              # rad
    envelope_m: float = 0.05        # L, Gaussian envelope width
    thermal_capacity_j_per_k: float = 50.0
    ambient_k: float = 293.15

    def __post_init__(self) -> None:
        for name in ("payload_kg", "reaction_kg", "r0_m", "envelope_m",
                     "thermal_capacity_j_per_k"):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive")
        for name in ("k_internal", "c_internal", "k_support", "c_support",
                     "k_conv", "drive_n", "e_int_j"):
            if getattr(self, name) < 0:
                raise ValueError(f"{name} must be nonnegative")
        if not -1.0 <= self.alignment <= 1.0:
            raise ValueError("alignment must be in [-1, 1]")
        if not np.isfinite([self.k_wave, self.omega, self.phase]).all():
            raise ValueError("shape parameters must be finite")


def u_hyp(r: float, t: float, cfg: FieldMatterConfig) -> float:
    d = r - cfg.r0_m
    return (-cfg.e_int_j * cfg.alignment
            * np.cos(cfg.k_wave * d - cfg.omega * t + cfg.phase)
            * np.exp(-d**2 / (2 * cfg.envelope_m**2)))


def du_hyp_dr(r: float, t: float, cfg: FieldMatterConfig) -> float:
    d = r - cfg.r0_m
    env = np.exp(-d**2 / (2 * cfg.envelope_m**2))
    arg = cfg.k_wave * d - cfg.omega * t + cfg.phase
    return (-cfg.e_int_j * cfg.alignment * env
            * (-cfg.k_wave * np.sin(arg) - np.cos(arg) * d / cfg.envelope_m**2))


def du_hyp_dt(r: float, t: float, cfg: FieldMatterConfig) -> float:
    d = r - cfg.r0_m
    env = np.exp(-d**2 / (2 * cfg.envelope_m**2))
    arg = cfg.k_wave * d - cfg.omega * t + cfg.phase
    return (-cfg.e_int_j * cfg.alignment * env
            * (cfg.omega * np.sin(arg)))


def simulate(cfg: FieldMatterConfig, *, t_end: float = 4.0, n: int = 2001,
             y0: np.ndarray | None = None, rtol: float = 1e-9) -> dict:
    """State: [xp, vp, xr, vr, W_act, E_diss, I_support, W_field].
    Ledgers: energy E_mech + E_diss - W_act - W_field = const;
    momentum P - P0 - I_support = 0 (support is the only external
    force; the actuator and all interaction forces are internal)."""
    y_init = np.zeros(8)
    # Equilibrium placement: reaction body at the support anchor (xr=0),
    # payload at +r0, so separation = r0 with every spring unstressed
    # and only the actuator perturbs the assembly.
    y_init[0] = cfg.r0_m
    if y0 is not None:
        y_init[:4] = y0

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        xp, vp, xr, vr = y[:4]
        r = xp - xr
        f_act = cfg.drive_n * np.sin(2 * np.pi * cfg.drive_hz * t)
        f_spring = -cfg.k_internal * (r - cfg.r0_m) - cfg.c_internal * (vp - vr)
        f_conv = -cfg.k_conv * (r - cfg.r0_m)
        f_hyp = -du_hyp_dr(r, t, cfg)
        f_int_p = f_spring + f_conv + f_hyp + f_act   # on payload
        f_sup = -cfg.k_support * xr - cfg.c_support * vr
        f_int_r = -f_spring - f_conv - f_hyp - f_act  # reaction (Newton 3)
        diss = (cfg.c_internal * (vp - vr) ** 2 + cfg.c_support * vr**2)
        return np.array([
            vp, f_int_p / cfg.payload_kg,
            vr, (f_int_r + f_sup) / cfg.reaction_kg,
            f_act * (vp - vr),          # actuator work rate (internal pair)
            diss,                        # dissipation rate
            f_sup,                       # external impulse rate (support)
            du_hyp_dt(r, t, cfg),        # explicit field power channel
        ])

    t = np.linspace(0.0, t_end, n)
    sol = solve_ivp(rhs, (0.0, t_end), y_init, t_eval=t, rtol=rtol,
                    atol=rtol * 0.01, method="DOP853")
    if not sol.success:
        raise RuntimeError(f"field-matter integration failed: {sol.message}")
    Y = sol.y
    xp, vp, xr, vr = Y[0], Y[1], Y[2], Y[3]
    r = xp - xr
    ke = 0.5 * cfg.payload_kg * vp**2 + 0.5 * cfg.reaction_kg * vr**2
    pe = (0.5 * cfg.k_internal * (r - cfg.r0_m) ** 2 + 0.5 * cfg.k_support * xr**2
          + 0.5 * cfg.k_conv * (r - cfg.r0_m) ** 2
          + np.array([u_hyp(ri, ti, cfg) for ri, ti in zip(r, t)]))
    e_mech = ke + pe
    energy_residual = e_mech + Y[5] - Y[4] - Y[7] - e_mech[0]
    momentum = cfg.payload_kg * vp + cfg.reaction_kg * vr
    momentum_residual = momentum - momentum[0] - Y[6]
    com = (cfg.payload_kg * xp + cfg.reaction_kg * xr) / (
        cfg.payload_kg + cfg.reaction_kg)
    return {"t": t, "xp": xp, "vp": vp, "xr": xr, "vr": vr, "com": com,
            "separation": r, "kinetic_j": ke, "potential_j": pe,
            "actuator_work_j": Y[4], "dissipated_j": Y[5],
            "support_impulse": Y[6], "field_power_integral_j": Y[7],
            "energy_residual_j": energy_residual,
            "momentum": momentum, "momentum_residual": momentum_residual,
            "temperature_k": cfg.ambient_k + Y[5] / cfg.thermal_capacity_j_per_k,
            "config": cfg}
