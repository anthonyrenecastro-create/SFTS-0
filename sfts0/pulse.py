"""Virtual pulse / charge-discharge bookkeeping (CQEB primitives).

Pure arithmetic on virtual quantities, per the master directive:
    E_del      = P_peak * tau            (delivered energy, J)
    E_internal = E_del / eta_dis
    E_source   = E_internal / eta_ch
    t_charge   = E_source / P_charge
with explicit thermal loss and cooldown. The default example values
(1 W charge, 10 W simulated peak, 0.1 s, 1 J delivered) are VIRTUAL
EXAMPLE VALUES, not hardware ratings. There is no activation setting
and no path from this module to any physical device.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class PulseSpec:
    p_charge_w: float = 1.0        # virtual charge power (W)
    p_peak_w: float = 10.0         # simulated peak discharge power (W)
    tau_s: float = 0.1             # discharge duration (s)
    eta_dis: float = 0.9           # discharge efficiency (0, 1]
    eta_ch: float = 0.9            # charge efficiency (0, 1]
    thermal_capacity_j_per_k: float = 100.0   # virtual sink (J/K)
    cooldown_tau_s: float = 60.0   # exponential cooldown constant (s)

    def __post_init__(self) -> None:
        for name in ("p_charge_w", "p_peak_w", "tau_s",
                     "thermal_capacity_j_per_k", "cooldown_tau_s"):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive")
        for name in ("eta_dis", "eta_ch"):
            if not 0 < getattr(self, name) <= 1:
                raise ValueError(f"{name} must be in (0, 1]")


@dataclass(frozen=True)
class PulseBudget:
    e_delivered_j: float
    e_internal_j: float
    e_source_j: float
    t_charge_s: float
    e_loss_discharge_j: float
    e_loss_charge_j: float
    delta_t_k: float               # temperature rise of the virtual sink

    @property
    def e_loss_total_j(self) -> float:
        return self.e_loss_discharge_j + self.e_loss_charge_j


def pulse_budget(spec: PulseSpec) -> PulseBudget:
    e_del = spec.p_peak_w * spec.tau_s
    e_internal = e_del / spec.eta_dis
    e_source = e_internal / spec.eta_ch
    return PulseBudget(
        e_delivered_j=e_del,
        e_internal_j=e_internal,
        e_source_j=e_source,
        t_charge_s=e_source / spec.p_charge_w,
        e_loss_discharge_j=e_internal - e_del,
        e_loss_charge_j=e_source - e_internal,
        delta_t_k=(e_source - e_del) / spec.thermal_capacity_j_per_k,
    )


def cooldown_time_s(spec: PulseSpec, *, fraction: float = 0.05) -> float:
    """Time for the virtual sink to shed (1 - fraction) of a pulse's heat."""
    import math

    if not 0 < fraction < 1:
        raise ValueError("fraction must be in (0, 1)")
    return -spec.cooldown_tau_s * math.log(fraction)
