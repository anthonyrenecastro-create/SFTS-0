"""IFT layer: ten bounded normalized reaction-diffusion fields.

Canonical field order (formalized CRP sec. 3 / UST sec. 6):
Architect, Messenger, Transformer, Smoother, Regulator, Filter,
Foundation, Magnet, Attractor, Finisher.

Dynamics on the UST surface's L0 spectral basis (K modes):
    phi_dot_i = -P_i(L0) phi_i + f_i(phi) + s_i + B_i u
with P_i nonnegative spectral operators whose coefficients are the
verified archive's (chaos_benchmark.py, reproduced unchanged):
base 0.12*lam; field 0: 0.12*(lam-0.4)^2; fields 3, 6: +0.02 lam^2;
field 9: +0.01 lam^3. The reaction functions f_i are likewise the
archive's exact stated forms. Cross-coupling is bounded (tanh) with a
seeded matrix; the ten fields are a reduced computational model — they
are NOT ten measured physical forces, and the reduced spectral model
is kept distinct from any full field model.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

FIELD_NAMES = ("Architect", "Messenger", "Transformer", "Smoother",
               "Regulator", "Filter", "Foundation", "Magnet", "Attractor",
               "Finisher")
R_GROWTH = 0.4
S_SAT = 0.7


def reaction(x: np.ndarray) -> np.ndarray:
    """The archive's exact ten reaction functions, elementwise on fields.

    x has shape (10, n_points)."""
    r, s = R_GROWTH, S_SAT
    return np.array([
        r * x[0] - s * x[0] ** 3,
        r * np.sin(x[1]) - s * x[1],
        r * x[2] - s * x[2] ** 3,
        -s * x[3] ** 5 - r * x[3],
        r * np.log1p(x[4] ** 2) - s * x[4] ** 3,
        -s * x[5] ** 3,
        -r * x[6],
        r * np.tanh(x[7]) - s * x[7] ** 3,
        r * x[8] ** 2 - s * x[8] ** 3,
        -r * x[9],
    ])


def spectral_coefficients(lam: np.ndarray) -> np.ndarray:
    """P_i(lam) for the ten fields; shape (10, K). Nonnegative for lam>=0
    except field 0's (lam-0.4)^2 which is also >= 0."""
    lam = np.maximum(lam, 0.0)
    p = np.broadcast_to(0.12 * lam, (10, len(lam))).copy()
    p[0] = 0.12 * (lam - 0.4) ** 2
    p[3] += 0.02 * lam ** 2
    p[6] += 0.02 * lam ** 2
    p[9] += 0.01 * lam ** 3
    return p


def simulate_fields(L0: np.ndarray, *, k_modes: int = 8, t_end: float = 10.0,
                    seed: int = 512, coupling_scale: float = 0.2,
                    drive: np.ndarray | None = None,
                    rtol: float = 1e-8) -> dict:
    """Integrate the ten fields in the L0 spectral basis with the
    archive's energy bookkeeping: storage 0.5|Y|^2 plus independently
    evaluated source/dissipation fluxes (ledger residual reported)."""
    ev, U = eigh(L0)
    K = min(k_modes, len(ev))
    lam = np.maximum(ev[:K], 0.0)
    U = U[:, :K]
    rng = np.random.default_rng(seed)
    C = rng.normal(size=(10, 10)) * 0.08
    np.fill_diagonal(C, 0.0)
    if drive is None:
        drive = np.zeros((10, K))
    p = spectral_coefficients(lam)

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        f = y[:10 * K].reshape(10, K)
        x = f @ U.T
        coup = coupling_scale * np.tanh(C @ x + (drive @ U if drive.any() else 0.0))
        react = reaction(x) + coup
        df = -p * f + react @ U
        diss = float(np.sum(p * f * f))
        source = float(np.sum(x * react))
        return np.r_[df.ravel(), source, diss]

    z0 = rng.normal(scale=0.2, size=10 * K)
    t = np.linspace(0.0, t_end, 201)
    sol = solve_ivp(rhs, (0.0, t_end), np.r_[z0, 0.0, 0.0], t_eval=t,
                    rtol=rtol, atol=rtol * 0.01, method="DOP853")
    if not sol.success:
        raise RuntimeError(f"IFT integration failed: {sol.message}")
    Y = sol.y[:10 * K]
    storage = 0.5 * np.sum(Y * Y, axis=0)
    residual = storage - storage[0] - sol.y[10 * K] + sol.y[10 * K + 1]
    return {"t": t, "coeffs": Y, "storage": storage,
            "ledger_residual_max": float(np.max(np.abs(residual))),
            "finite": bool(np.isfinite(Y).all()),
            "field_names": FIELD_NAMES, "k_modes": K}
