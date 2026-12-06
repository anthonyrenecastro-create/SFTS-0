"""CQEB layer — virtual charge/discharge bank over `sfts0.pulse`.

A stateful VIRTUAL bank: stored energy, thermal state, cooldown
enforcement, duty-cycle accounting. Low-energy operation only, using
the directive's virtual example scale (1 W charge, 10 W simulated
peak, 0.1 s, 1 J delivered). Stored energy is never counted as a power
source; peak and average power are reported separately. There is no
4 GW setting and no path to hardware.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .pulse import PulseSpec, pulse_budget


class CQEBError(RuntimeError):
    """Typed refusal: the virtual bank will not perform the operation."""


@dataclass
class CQEBBank:
    spec: PulseSpec = PulseSpec()
    capacity_j: float = 10.0
    stored_j: float = 0.0
    heat_j: float = 0.0
    time_s: float = 0.0
    pulses: int = 0
    energy_delivered_total_j: float = 0.0
    _cooldown_until: float = field(default=0.0)

    def charge(self) -> dict:
        """One full charge cycle for a single pulse, per pulse_budget."""
        b = pulse_budget(self.spec)
        if self.stored_j + b.e_internal_j > self.capacity_j + 1e-12:
            raise CQEBError("insufficient virtual storage capacity")
        self.time_s += b.t_charge_s
        self.stored_j += b.e_internal_j
        self.heat_j += b.e_loss_charge_j
        return {"t_charge_s": b.t_charge_s, "stored_j": self.stored_j}

    def discharge(self) -> dict:
        b = pulse_budget(self.spec)
        if self.time_s < self._cooldown_until:
            raise CQEBError(
                f"cooldown active until {self._cooldown_until:.2f} s "
                f"(now {self.time_s:.2f} s)")
        if self.stored_j < b.e_internal_j - 1e-12:
            raise CQEBError("insufficient stored energy for one pulse")
        self.stored_j -= b.e_internal_j
        self.heat_j += b.e_loss_discharge_j
        self.energy_delivered_total_j += b.e_delivered_j
        self.pulses += 1
        from .pulse import cooldown_time_s
        self._cooldown_until = self.time_s + cooldown_time_s(self.spec)
        return {"e_delivered_j": b.e_delivered_j,
                "p_peak_w": self.spec.p_peak_w,
                "p_average_w": (b.e_delivered_j / self.spec.tau_s
                                if self.pulses == 1 else
                                self.energy_delivered_total_j / self.time_s),
                "delta_t_k": b.delta_t_k, "stored_j": self.stored_j}

    def wait(self, seconds: float) -> None:
        if seconds < 0:
            raise ValueError("cannot wait a negative duration")
        self.time_s += seconds
        # exponential shed of accumulated heat over the same constant
        import math
        self.heat_j *= math.exp(-seconds / self.spec.cooldown_tau_s)
