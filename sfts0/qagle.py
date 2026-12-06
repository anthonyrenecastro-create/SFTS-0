"""QAGLE layer — effective complex order parameter, own ledger.

Reproduces the archived QAGLE v1.1 coupling structure used by the
verified CRP benchmark (chaos_benchmark.py): in the L0 spectral basis,

    rho(lam) = 0.12 + 0.1 lam
    drift(w) = 0.3 w - 0.8 |w|^2 w + v,   v = 0.15 tanh(x_Architect)
    hpsi     = 0.25 lam psi + U^T (0.2 |w|^2 w)
    dpsi     = -rho psi + U^T drift - i hpsi,   w = U psi

psi is an EFFECTIVE dissipative order parameter, not a normalized
quantum state. Its energy ledger is kept SEPARATE from the IFT ledger:
the only coupling is the bounded exchange v above, and ledgers are not
combined (cross-terms and exchange signs are not derived here).
Gauge covariance is checked on the discrete covariant Dirichlet energy
with a connection A on edges: under psi'_v = e^{i chi_v} psi_v and
A'_e = A_e + chi_head - chi_tail the energy is invariant (formalized
QAGLE v1.1, gauge section).
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh


def simulate_qagle(L0: np.ndarray, exchange: np.ndarray, *,
                   k_modes: int = 8, t_end: float = 10.0, seed: int = 512,
                   rtol: float = 1e-8) -> dict:
    """exchange: (n_vertices,) real field, the IFT Architect trace x_0
    sampled at vertices (constant in time in this reduced coupling)."""
    ev, U = eigh(L0)
    K = min(k_modes, len(ev))
    lam = np.maximum(ev[:K], 0.0)
    U = U[:, :K]
    rho = 0.12 + 0.1 * lam
    v = 0.15 * np.tanh(exchange)
    rng = np.random.default_rng(seed)
    psi0 = rng.normal(scale=0.2, size=K) + 1j * rng.normal(scale=0.2, size=K)

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        psi = y[:K] + 1j * y[K:2 * K]
        w = U @ psi
        drift = 0.3 * w - 0.8 * np.abs(w) ** 2 * w + v
        hpsi = 0.25 * lam * psi + U.T @ (0.2 * np.abs(w) ** 2 * w)
        dpsi = -rho * psi + U.T @ drift - 1j * hpsi
        diss = float(np.sum(rho * np.abs(psi) ** 2))
        source = float(np.real(np.vdot(w, drift)))
        return np.r_[dpsi.real, dpsi.imag, source, diss]

    y0 = np.r_[psi0.real, psi0.imag, 0.0, 0.0]
    t = np.linspace(0.0, t_end, 201)
    sol = solve_ivp(rhs, (0.0, t_end), y0, t_eval=t, rtol=rtol,
                    atol=rtol * 0.01, method="DOP853")
    if not sol.success:
        raise RuntimeError(f"QAGLE integration failed: {sol.message}")
    Y = sol.y[:2 * K]
    storage = 0.5 * np.sum(Y * Y, axis=0)
    residual = storage - storage[0] - sol.y[2 * K] + sol.y[2 * K + 1]
    psi_end = sol.y[:K, -1] + 1j * sol.y[K:2 * K, -1]
    return {"t": t, "psi_coeffs": Y, "storage": storage,
            "ledger_residual_max": float(np.max(np.abs(residual))),
            "finite": bool(np.isfinite(Y).all()),
            "equilibrium_residual": float(np.max(np.abs(
                rhs(t_end, sol.y[:, -1])[:2 * K]))),
            "psi_final": psi_end, "ledger": "qagle-separate"}


def covariant_energy(psi_v: np.ndarray, edges: list, conn: np.ndarray) -> float:
    """sum_e |psi_head - e^{i A_e} psi_tail|^2 + sum_v 0.4 |psi_v|^4."""
    e = 0.0
    for k, (a, b) in enumerate(edges):
        e += abs(psi_v[b] - np.exp(1j * conn[k]) * psi_v[a]) ** 2
    return float(e + 0.4 * np.sum(np.abs(psi_v) ** 4))


def gauge_transform(psi_v: np.ndarray, edges: list, conn: np.ndarray,
                    chi: np.ndarray):
    """psi' = e^{i chi} psi; A'_e = A_e + chi_head - chi_tail."""
    psi2 = np.exp(1j * chi) * psi_v
    conn2 = np.array([conn[k] + chi[b] - chi[a]
                      for k, (a, b) in enumerate(edges)])
    return psi2, conn2
