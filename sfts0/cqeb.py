"""CQEB layer — virtual charge/discharge bank over the preserved
`sfts0.pulse.PulseBudget` (the supplied starter calculator, verbatim).

Stateful VIRTUAL bank only: stored internal joules, cycle timing with
the starter's sequential recharge + duration + cooling period, and
typed refusals (insufficient storage, cooldown active). Stored energy
is never counted as a power source; peak and average delivered power
are reported separately. No hardware interface exists.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .pulse import PulseBudget


class CQEBError(RuntimeError):
    """Typed refusal: the virtual bank will not perform the operation."""


@dataclass
class CQEBBank:
    budget: PulseBudget = PulseBudget()
    stored_j: float = 0.0            # internal usable joules held
    time_s: float = 0.0
    pulses: int = 0
    delivered_total_j: float = 0.0
    _cooldown_until: float = field(default=0.0)

    def _calc(self) -> dict:
        try:
            return self.budget.calculate()
        except ValueError as e:
            raise CQEBError(str(e)) from e

    def charge(self) -> dict:
        b = self._calc()
        if self.stored_j + b["internal_usable_j"] > \
                self.budget.usable_capacity_j + 1e-12:
            raise CQEBError("insufficient virtual storage capacity")
        self.time_s += b["recharge_s"]
        self.stored_j += b["internal_usable_j"]
        return {"recharge_s": b["recharge_s"], "stored_j": self.stored_j}

    def discharge(self) -> dict:
        b = self._calc()
        if self.time_s < self._cooldown_until:
            raise CQEBError(
                f"cooldown active until {self._cooldown_until:.3f} s "
                f"(now {self.time_s:.3f} s)")
        if self.stored_j < b["internal_usable_j"] - 1e-12:
            raise CQEBError("insufficient stored energy for one pulse")
        self.stored_j -= b["internal_usable_j"]
        self.delivered_total_j += b["delivered_j"]
        self.pulses += 1
        self._cooldown_until = (self.time_s + self.budget.duration_s
                                + self.budget.cooling_s)
        self.time_s += self.budget.duration_s
        return {"delivered_j": b["delivered_j"],
                "peak_w": self.budget.peak_w,
                "average_delivered_w_over_cycle": b["average_delivered_w"],
                "stored_j": self.stored_j}

    def wait(self, seconds: float) -> None:
        if seconds < 0:
            raise ValueError("cannot wait a negative duration")
        self.time_s += seconds
