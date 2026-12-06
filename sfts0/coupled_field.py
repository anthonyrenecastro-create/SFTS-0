"""Coupled field engine (SFTS-0.2 section 4).

Integrates the four computational layers through explicit state,
observation maps and coupling operators:

- WFB (sfts0.wfb): full six-term h(u) + travelling tensor, with three
  explicitly separated modes (WFBMode). DIAGNOSTIC_ONLY never modifies
  any trajectory. PRESCRIBED_CONTROL lets a bounded, externally
  prescribed signal derived from the WFB phase modulate the IFT drive
  (conventional control path). EFFECTIVE_INTERACTION exposes a bounded
  dimensionless alignment + energy-scale pair for the field-matter
  engine's DECLARED hypothetical potential — it supplies a shape and a
  bounded factor in [-1, 1], never a force by itself.
- IFT (sfts0.ift): the ten fields on the UST surface's L0 basis.
- QAGLE (sfts0.qagle): effective order parameter, own ledger, with the
  dissipation / driving / reversible-exchange split reported.
- UST/HRM (sfts0.ust_hrm): Hodge structure, harmonic projection
  (protected circulation modes), spectral coarse-graining, and an
  explicit internal-to-observable projection map. Internal manifold
  coordinates are NOT physical spatial dimensions.
"""

from __future__ import annotations

import enum

import numpy as np
from scipy.linalg import eigh

from . import ift, qagle
from .ust_hrm import Surface, harmonic_project
from .wfb import WFBConfig, bridging


class WFBMode(enum.Enum):
    DIAGNOSTIC_ONLY = "diagnostic_only"
    PRESCRIBED_CONTROL = "prescribed_control"
    EFFECTIVE_INTERACTION = "effective_interaction"


def observable_projection(surface: Surface, edge_coeffs: np.ndarray) -> dict:
    """Internal -> observable map: harmonic (protected) circulation
    content vs nonharmonic content of a 1-form coefficient vector."""
    harm = harmonic_project(surface.L1, edge_coeffs)
    total2 = float(edge_coeffs @ edge_coeffs)
    if total2 <= 0:
        return {"harmonic_fraction": 0.0, "nonharmonic_fraction": 0.0,
                "protected_modes": 2 * surface.g}
    # Fractions of the QUADRATIC (energy-like) content: the projection
    # is orthogonal, so the squared norms sum exactly to the total.
    return {"harmonic_fraction": float(harm @ harm) / total2,
            "nonharmonic_fraction": float(
                (edge_coeffs - harm) @ (edge_coeffs - harm)) / total2,
            "protected_modes": 2 * surface.g}


def coarse_grain(L: np.ndarray, x: np.ndarray, ell: float) -> np.ndarray:
    """Spectral coarse-graining exp(-ell^2 L) x (heat-kernel smoothing)."""
    ev, U = eigh(L)
    return U @ (np.exp(-ell**2 * np.maximum(ev, 0.0)) * (U.T @ x))


class CoupledField:
    """One coupled run of IFT + QAGLE + WFB over a UST surface."""

    def __init__(self, surface: Surface, *, mode: WFBMode =
                 WFBMode.DIAGNOSTIC_ONLY, wfb_cfg: WFBConfig = WFBConfig(),
                 k_modes: int = 8, seed: int = 512):
        self.surface = surface
        self.mode = mode
        self.wfb_cfg = wfb_cfg
        self.k_modes = k_modes
        self.seed = seed

    def _wfb_diagnostic(self, t_phase: float) -> dict:
        rng = np.random.default_rng(self.seed)
        ax = np.linspace(0.0, 1.0, 8)
        gx, gy, gz = np.meshgrid(ax, ax, ax, indexing="ij")
        env = np.exp(-((gx - .5) ** 2 + (gy - .5) ** 2 + (gz - .5) ** 2) / 0.08)
        psi = np.array([env * np.exp(1j * p) for p in (0.0, 0.9, 2.1)])
        return bridging(psi, self.wfb_cfg, spacing=1 / 7,
                        kvec=(2.0, 1.0, 0.0), phi=t_phase)

    def run(self, *, t_end: float = 4.0, phase: float = 0.0) -> dict:
        diag = self._wfb_diagnostic(phase)
        drive = None
        if self.mode is WFBMode.PRESCRIBED_CONTROL:
            # Bounded externally prescribed modulation of the IFT drive:
            # amplitude from the (bounded) alignment, sign from phase.
            rng = np.random.default_rng(self.seed)
            base = rng.normal(size=(10, self.k_modes))
            drive = base * (0.5 * diag["alignment"])
        fields = ift.simulate_fields(self.surface.L0, k_modes=self.k_modes,
                                     t_end=t_end, seed=self.seed, drive=drive)
        # QAGLE exchange input: IFT Architect field reconstructed at vertices.
        ev, U = eigh(self.surface.L0)
        K = fields["k_modes"]
        architect = fields["coeffs"][:K, -1] @ U[:, :K].T
        qag = qagle.simulate_qagle(self.surface.L0, architect,
                                   k_modes=self.k_modes, t_end=t_end,
                                   seed=self.seed)
        return {
            "mode": self.mode.value,
            "wfb": {"B": diag["B"], "b": diag["b"],
                    "alignment": diag["alignment"],
                    "affects_motion": self.mode is not WFBMode.DIAGNOSTIC_ONLY},
            "ift_storage_final": float(fields["storage"][-1]),
            "ift_ledger_residual_max": fields["ledger_residual_max"],
            "qagle_storage_final": float(qag["storage"][-1]),
            "qagle_ledger_residual_max": qag["ledger_residual_max"],
            "qagle_equilibrium_residual": qag["equilibrium_residual"],
            "ledgers_combined": False,
        }

    def effective_coupling(self, phase: float = 0.0) -> dict:
        """For EFFECTIVE_INTERACTION mode only: the bounded factor the
        field-matter engine may use inside its declared potential.
        Returns a dimensionless alignment in [-1, 1]; the ENERGY scale
        is chosen and declared by the caller (hypothetical, swept)."""
        if self.mode is not WFBMode.EFFECTIVE_INTERACTION:
            raise RuntimeError("effective coupling requires "
                               "EFFECTIVE_INTERACTION mode")
        diag = self._wfb_diagnostic(phase)
        return {"alignment": float(np.clip(diag["alignment"], -1.0, 1.0)),
                "dimensionless": True,
                "is_force": False}
