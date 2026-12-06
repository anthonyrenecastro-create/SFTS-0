"""CRP layer — chaos-reduction control on the verified Lorenz benchmark.

Plant: Lorenz system (sigma=10, rho=28, beta=8/3) with the archive's
nonzero target. Controllers compared under MATCHED caps and budgets:
open loop, PID, fixed gain (k=3 and k=20), and the CRP adaptive law

    req(x) = max(0, e.f(x)/|e|^2 + rate),   k = min(kmax, req),
    u = -k e,   e = x - target.

Lyapunov certificate: V = 0.5 e^T P e (P = I by default); the sampled
condition dV/dt <= -2 rho V is EVALUATED and violations are counted
and reported. A small final error never auto-issues a PASS: the
certificate outcome is reported separately, and infeasible caps are
reported as infeasible (the archive's low-cap case fails observably).
The analytic Jacobian is validated against finite differences.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

SIG, RHO, BETA = 10.0, 28.0, 8.0 / 3.0
TARGET = np.array([np.sqrt(BETA * (RHO - 1))] * 2 + [RHO - 1])
CONTROLLERS = ("open", "pid", "fixed3", "fixed20", "adaptive")


def f(x: np.ndarray) -> np.ndarray:
    a, b, c = x
    return np.array([SIG * (b - a), a * (RHO - c) - b, a * b - BETA * c])


def jac(x: np.ndarray) -> np.ndarray:
    a, b, c = x
    return np.array([[-SIG, SIG, 0.0], [RHO - c, -1.0, -a],
                     [b, a, -BETA]])


def jac_fd_error(x: np.ndarray, eps: float = 1e-6) -> float:
    """Max |analytic - finite-difference| Jacobian entry at x."""
    J = jac(x)
    Jfd = np.column_stack([
        (f(x + eps * e) - f(x - eps * e)) / (2 * eps) for e in np.eye(3)])
    return float(np.max(np.abs(J - Jfd)))


def required_gain(x: np.ndarray, rate: float = 0.5) -> float:
    e = x - TARGET
    q = float(e @ e)
    if q <= 1e-24:
        return 0.0
    return max(0.0, float(e @ f(x)) / q + rate)


def control(x: np.ndarray, kind: str, *, kmax: float = 20.0,
            rate: float = 0.5, int_e: np.ndarray | None = None,
            prev_e: np.ndarray | None = None, dt: float = 0.02):
    """Returns (u, gain_used, required). PID gains are matched in scale
    to fixed3 (kp=3) with the same instantaneous force envelope
    |u_i| <= kmax |e_i| applied to every controller."""
    e = x - TARGET
    req = required_gain(x, rate)
    if kind == "open":
        return np.zeros(3), 0.0, req
    if kind == "fixed3":
        k = min(3.0, kmax)      # fixed gains respect the configured cap
    elif kind == "fixed20":
        k = min(20.0, kmax)     # (SFTS-0 defect fix: was uncapped)
    elif kind == "adaptive":
        k = min(kmax, req)
    elif kind == "pid":
        kp, ki, kd = 3.0, 0.5, 0.1
        # Derivative on measurement: de/dt = f(x) + u exactly, so the
        # PID law is algebraic in u and solvable in closed form:
        # u = -(kp e + ki int_e + kd f(x)) / (1 + kd).
        ie = int_e if int_e is not None else np.zeros(3)
        u = -(kp * e + ki * ie + kd * f(x)) / (1.0 + kd)
        cap = kmax * np.maximum(np.abs(e), 1e-9)
        return np.clip(u, -cap, cap), kp, req
    else:
        raise ValueError(f"unknown controller {kind!r}")
    return -k * e, k, req


def run_lorenz(x0: np.ndarray, kind: str, *, kmax: float = 20.0,
               rate: float = 0.5, t_end: float = 30.0,
               rtol: float = 1e-9) -> dict:
    """Integrate one controlled trajectory; certificate violations are
    sampled on the output grid and reported, never hidden."""
    dt_out = t_end / 1500

    gains_used: list[float] = []

    def ode(t: float, y: np.ndarray) -> np.ndarray:
        x = y[:3]
        u, g_used, _ = control(x, kind, kmax=kmax, rate=rate, int_e=y[5:8])
        gains_used.append(g_used)
        return np.r_[f(x) + u, u @ u, np.linalg.norm(u), (x - TARGET)]

    y0 = np.r_[np.asarray(x0, float), 0.0, 0.0, np.zeros(3)]
    t = np.linspace(0.0, t_end, 1501)
    sol = solve_ivp(ode, (0.0, t_end), y0, t_eval=t, rtol=rtol,
                    atol=rtol * 0.01, method="DOP853")
    if not sol.success:
        raise RuntimeError(f"Lorenz integration failed: {sol.message}")
    X = sol.y[:3].T
    int_e = sol.y[5:8].T  # integrated error, for exact PID replay
    errs = np.linalg.norm(X - TARGET, axis=1)
    violations = 0
    max_req = 0.0
    for i, x in enumerate(X):
        u, _, req = control(x, kind, kmax=kmax, rate=rate,
                            int_e=int_e[i])
        max_req = max(max_req, req)
        e = x - TARGET
        if np.linalg.norm(e) > 1e-8:
            dV = float(e @ (f(x) + u))
            if dV + 2 * rate * 0.5 * float(e @ e) > 1e-8:
                violations += 1
    return {"max_gain_used": float(max(gains_used, default=0.0)),
            "final_error": float(errs[-1]),
            "median_error_tail": float(np.median(errs[-250:])),
            "control_effort": float(sol.y[3, -1]),
            "integrated_force": float(sol.y[4, -1]),
            "max_required_gain": float(max_req),
            "sampled_violations": int(violations),
            "feasible_at_cap": bool(max_req <= kmax + 1e-9),
            "trajectory_error": errs, "time": t}
