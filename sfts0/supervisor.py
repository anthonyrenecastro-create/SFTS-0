"""Supervisor — simulation state machine.

SAFE -> PREPARE -> ARM -> TEST -> MEASURE -> COOL -> SAFE, with any
failed gate -> ABORT (latched in ISOLATE until an explicit reset).
Gates reject: nonfinite inputs, unknown units, insufficient virtual
storage, excessive bounds, solver failure, unqualified plant,
constraint violation, stale observation, missing authorization.
The supervisor guards VIRTUAL actuation inside the simulator only;
it has no hardware side effects.
"""

from __future__ import annotations

import enum
from dataclasses import dataclass, field

import numpy as np


class State(enum.Enum):
    SAFE = "SAFE"
    PREPARE = "PREPARE"
    ARM = "ARM"
    TEST = "TEST"
    MEASURE = "MEASURE"
    COOL = "COOL"
    ABORT = "ABORT"
    ISOLATE = "ISOLATE"


class GateError(RuntimeError):
    def __init__(self, reason: str):
        super().__init__(reason)
        self.reason = reason


_FLOW = {State.SAFE: State.PREPARE, State.PREPARE: State.ARM,
         State.ARM: State.TEST, State.TEST: State.MEASURE,
         State.MEASURE: State.COOL, State.COOL: State.SAFE}
KNOWN_UNITS = {"m", "kg", "s", "N", "J", "W", "K", "Hz", "rad"}


@dataclass
class Context:
    inputs: np.ndarray = field(default_factory=lambda: np.zeros(1))
    units: tuple = ("m",)
    stored_j: float = 0.0
    required_j: float = 0.0
    bounds_ok: bool = True
    solver_ok: bool = True
    plant_qualified: bool = False
    constraints_ok: bool = True
    observation_age_s: float = 0.0
    max_observation_age_s: float = 5.0
    authorized: bool = False
    timestamp_s: float | None = None


@dataclass
class Supervisor:
    state: State = State.SAFE
    log: list = field(default_factory=list)
    _last_timestamp: float | None = field(default=None, repr=False)

    def _gate(self, ctx: Context) -> None:
        if not np.isfinite(np.asarray(ctx.inputs, dtype=float)).all():
            raise GateError("nonfinite_input")
        # Energy and timing quantities: NaN comparisons are False, so
        # finiteness must be checked explicitly (SFTS-0 defect fix).
        for name, reason in (("stored_j", "nonfinite_energy_stored"),
                             ("required_j", "nonfinite_energy_required"),
                             ("observation_age_s", "nonfinite_observation_age")):
            if not np.isfinite(getattr(ctx, name)):
                raise GateError(reason)
        if ctx.stored_j < 0 or ctx.required_j < 0:
            raise GateError("negative_energy")
        if ctx.observation_age_s < 0:
            raise GateError("invalid_observation_age")
        if ctx.timestamp_s is not None:
            if not np.isfinite(ctx.timestamp_s):
                raise GateError("invalid_timestamp")
            if (self._last_timestamp is not None
                    and ctx.timestamp_s < self._last_timestamp):
                raise GateError("invalid_timestamp_nonmonotonic")
        if any(u not in KNOWN_UNITS for u in ctx.units):
            raise GateError("unknown_units")
        if ctx.stored_j < ctx.required_j:
            raise GateError("insufficient_virtual_storage")
        if not ctx.bounds_ok:
            raise GateError("excessive_bounds")
        if not ctx.solver_ok:
            raise GateError("solver_failure")
        if not ctx.plant_qualified:
            raise GateError("unqualified_plant")
        if not ctx.constraints_ok:
            raise GateError("constraint_violation")
        if ctx.observation_age_s > ctx.max_observation_age_s:
            raise GateError("stale_observation")
        if not ctx.authorized:
            raise GateError("missing_authorization")

    def advance(self, ctx: Context) -> State:
        if self.state in (State.ABORT, State.ISOLATE):
            raise GateError("aborted_latched_reset_required")
        try:
            self._gate(ctx)
        except GateError as e:
            self.state = State.ABORT
            self.log.append(f"ABORT: {e.reason}")
            raise
        if ctx.timestamp_s is not None:
            self._last_timestamp = ctx.timestamp_s
        nxt = _FLOW[self.state]
        self.log.append(f"{self.state.value} -> {nxt.value}")
        self.state = nxt
        return self.state

    def reset(self) -> State:
        self._last_timestamp = None
        self.state = State.SAFE
        self.log.append("RESET -> SAFE")
        return self.state
