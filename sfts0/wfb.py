"""Wave Form Bridging (WFB) — diagnostic layer, revised formulation.

Implements the six-term h(u) of the revised WFB document exactly:

    h = sum_i c_i q_i  +  mu4 sum_i q_i^2
      + r8 sum_i [ sinh(sqrt(q_i+eps)) - sinh(sqrt(eps)) ]
      + chi sum_i q_i ln(q_i+eps)
      + chi7 sum_{i<j} q_i q_j
      + sum_{i<j} lam_ij Re(u_i* u_j)

with q_i = |psi_i|^2 / rho0 and u_i = psi_i / sqrt(rho0), and the
travelling tensor T_ijk(r,t) = A sin(k.r - Omega t + phi).
B_ijk = E0 * rho0 * integral(T_ijk * h dV)  [J-shaped diagnostic].

B is a DIAGNOSTIC. It is not energy generation and not a physical
force; no equation of motion in this package consumes B. Modes:
diagnostic_only (the only mode implemented here). b = B / E0 and the
bounded signed alignment are reported as diagnostics.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class WFBConfig:
    rho0: float = 1.0            # reference density (normalization)
    e0: float = 1.0              # E0 scale (J-shaped diagnostic prefactor)
    eps: float = 1e-6            # regularization, per source document
    mu4: float = 0.05            # illustrative source values, NOT measured
    r8: float = 0.05             # constants (source doc, sec. on h(u))
    chi: float = 0.05
    chi7: float = 0.05
    c: tuple = ()                # linear coefficients c_i (default ones)
    lam: float = 0.05            # phase coupling lam_ij (uniform default)

    def __post_init__(self) -> None:
        if self.rho0 <= 0 or self.eps <= 0:
            raise ValueError("rho0 and eps must be positive")


def h_of_psi(psi: np.ndarray, cfg: WFBConfig) -> np.ndarray:
    """Pointwise h(u); psi has shape (N, ...) complex. Returns real array."""
    psi = np.asarray(psi, dtype=complex)
    n = psi.shape[0]
    q = np.abs(psi) ** 2 / cfg.rho0
    u = psi / np.sqrt(cfg.rho0)
    c = np.asarray(cfg.c if cfg.c else np.ones(n))
    h = np.tensordot(c, q, axes=(0, 0))
    h = h + cfg.mu4 * np.sum(q**2, axis=0)
    h = h + cfg.r8 * np.sum(np.sinh(np.sqrt(q + cfg.eps))
                            - np.sinh(np.sqrt(cfg.eps)), axis=0)
    h = h + cfg.chi * np.sum(q * np.log(q + cfg.eps), axis=0)
    cross = sum(q[i] * q[j] for i in range(n) for j in range(i + 1, n))
    phase = sum(np.real(np.conj(u[i]) * u[j])
                for i in range(n) for j in range(i + 1, n))
    return h + cfg.chi7 * cross + cfg.lam * phase


def tensor_field(shape, spacing, *, amplitude=1.0, kvec=(1.0, 0.0, 0.0),
                 omega=0.0, t=0.0, phi=0.0) -> np.ndarray:
    """T(r, t) = A sin(k.r - Omega t + phi) on a regular grid (real)."""
    axes = [np.arange(s) * spacing for s in shape]
    gx, gy, gz = np.meshgrid(*axes, indexing="ij")
    phase = kvec[0] * gx + kvec[1] * gy + kvec[2] * gz - omega * t + phi
    return amplitude * np.sin(phase)


def bridging(psi: np.ndarray, cfg: WFBConfig, *, spacing: float = 0.1,
             **tkwargs) -> dict:
    """B = E0 rho0 ∫ T h dV by trapezoid quadrature; bounded alignment."""
    h = h_of_psi(psi, cfg)
    T = tensor_field(h.shape, spacing, **tkwargs)
    def vol(a: np.ndarray) -> float:
        for _ in range(3):
            a = np.trapezoid(a, dx=spacing, axis=0)
        return float(a)

    integral = vol(T * h)
    B = cfg.e0 * cfg.rho0 * integral
    norm = vol(np.abs(T) * np.abs(h))
    alignment = (integral / norm) if norm > 0 else 0.0
    return {"B": B, "b": B / cfg.e0, "alignment": float(alignment),
            "h_max": float(np.max(np.abs(h))), "mode": "diagnostic_only",
            "affects_motion": False}
