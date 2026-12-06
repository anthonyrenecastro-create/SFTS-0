"""Theoretical SFTS v3.0 scaling calculator — READ-ONLY arithmetic.

Physically separated from the simulator: this module imports nothing
from the engine and controls nothing. It represents the PROPOSED
v3.0 architecture (50-100 MW continuous generation, 4 GW peak
discharge) as declared design numbers. Electrical pulse power is not
experimentally demonstrated field-transit performance, and no output
of this calculator is a measured capability or a travel time.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class ScalingSpec:
    continuous_mw: float = 75.0     # proposed continuous generation
    peak_gw: float = 4.0            # proposed peak discharge
    pulse_s: float = 0.1            # discharge duration

    def __post_init__(self) -> None:
        if not 50.0 <= self.continuous_mw <= 100.0:
            raise ValueError("continuous generation is the proposed "
                             "50-100 MW architecture range")
        if self.peak_gw <= 0 or self.pulse_s <= 0:
            raise ValueError("peak and pulse must be positive")


def scaling_budget(spec: ScalingSpec, *, eta: float = 0.81) -> dict:
    """Energy bookkeeping at the proposed scale. eta is an ASSUMED
    round-trip efficiency for illustration, labeled as such."""
    if not 0 < eta <= 1:
        raise ValueError("eta must be in (0, 1]")
    e_delivered = spec.peak_gw * 1e9 * spec.pulse_s
    e_source = e_delivered / eta
    t_recharge = e_source / (spec.continuous_mw * 1e6)
    cycle = t_recharge + spec.pulse_s
    return {"label": "THEORETICAL — proposed v3.0 architecture, "
                     "not demonstrated performance",
            "delivered_j_per_pulse": e_delivered,
            "source_j_per_pulse": e_source,
            "recharge_s": t_recharge,
            "cycle_s": cycle,
            "average_delivered_w": e_delivered / cycle,
            "peak_to_average_ratio": (spec.peak_gw * 1e9)
                                     / (e_delivered / cycle),
            "assumed_efficiency": eta}
