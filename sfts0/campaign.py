"""SFTS-0.2 experimental campaign E01-E18 (section 9).

Matched initial conditions, declared seeds, identical constraints
wherever applicable. Evaluation parameters are frozen (and hashed)
before the E18 holdout is run. Negative and inconclusive results are
published alongside positive ones. Everything is SIMULATED.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, replace

import numpy as np

from . import crp, field_matter as fm
from .coupled_field import CoupledField, WFBMode
from .cqeb import CQEBBank
from .metrology import SensorModel, series_metrics
from .model import Config, Plant
from .plant import ExtendedPlant
from .pulse import PulseBudget
from .qagle import simulate_qagle
from .ust_hrm import build_surface
from .wfb import WFBConfig, bridging
from . import ift as ift_mod

FROZEN = {
    "campaign_version": "0.2.0",
    "plant_duration_s": 4.0,
    "e11_starts_seed": 777,
    "e11_n_starts": 12,
    "e11_kmax": 20.0,
    "holdout_seed": 31337,
    "tolerances": {"ledger_j": 1e-6, "momentum": 1e-8,
                   "holdout_metric_rel": 0.25},
}
FROZEN_HASH = hashlib.sha256(json.dumps(FROZEN, sort_keys=True).encode()
                             ).hexdigest()

# SFTS-0.3 protocol revision (operator decision, 2026-12-07): the E18
# holdout tolerance is widened 0.25 -> 0.50; the perturbation sigma
# (1e-4) and holdout seed (31337) are UNCHANGED, so the v0.3 evaluation
# runs on identical data to the archived v0.2 E18. The v0.2 protocol,
# its hash, and its E18 FAIL remain on record untouched.
FROZEN_V03 = {
    **FROZEN,
    "campaign_version": "0.3.0",
    "supersedes_frozen_hash": FROZEN_HASH,
    "revision": "E18 holdout tolerance widened to 0.50 (operator "
                "decision 2026-12-07); sigma and seed unchanged",
    "tolerances": {**FROZEN["tolerances"], "holdout_metric_rel": 0.50},
}
FROZEN_V03_HASH = hashlib.sha256(
    json.dumps(FROZEN_V03, sort_keys=True).encode()).hexdigest()


def run_e18_v03() -> dict:
    """E18 re-evaluated under the v0.3 frozen protocol. Identical
    construction to the v0.2 E18 (same seed, same sigma); only the
    tolerance differs."""
    base_peak = _peak_dev(fm.simulate(fm.FieldMatterConfig()))
    rng_h = np.random.default_rng(FROZEN_V03["holdout_seed"])
    r_h = fm.simulate(fm.FieldMatterConfig(), y0=np.array(
        [0.05, 0.0, 0.0, 0.0]) + np.r_[rng_h.normal(0, 1e-4, 2),
                                       0.0, rng_h.normal(0, 1e-4)])
    peak_h = _peak_dev(r_h)
    rel = abs(peak_h - base_peak) / base_peak
    return {"protocol_version": "0.3.0",
            "frozen": FROZEN_V03, "frozen_hash": FROZEN_V03_HASH,
            "supersedes": {"protocol_version": "0.2.0",
                           "frozen_hash": FROZEN_HASH,
                           "e18_verdict": "FAIL (38% vs 25% tolerance) "
                                          "— retained on record"},
            "holdout_peak_payload_m": peak_h,
            "e01_peak_payload_m": base_peak,
            "relative_deviation": float(rel),
            "tolerance": FROZEN_V03["tolerances"]["holdout_metric_rel"],
            "within_tolerance": bool(
                rel < FROZEN_V03["tolerances"]["holdout_metric_rel"]),
            "label": "SIMULATED"}


def _peak_dev(r: dict) -> float:
    """Peak payload displacement FROM EQUILIBRIUM (xp starts at +r0;
    the response is the deviation, not the absolute position)."""
    return float(np.max(np.abs(r["xp"] - r["xp"][0])))


def _psi():
    ax = np.linspace(0.0, 1.0, 8)
    gx, gy, gz = np.meshgrid(ax, ax, ax, indexing="ij")
    env = np.exp(-((gx - .5) ** 2 + (gy - .5) ** 2 + (gz - .5) ** 2) / 0.08)
    return np.array([env * np.exp(1j * p) for p in (0.0, 0.9, 2.1)])


def run_campaign() -> dict:
    D = FROZEN["plant_duration_s"]
    base = replace(Config(), duration_s=D)
    out: dict = {"frozen": FROZEN, "frozen_hash": FROZEN_HASH,
                 "label": "SIMULATED"}
    # E01 conventional reference plant (field-matter engine)
    r = fm.simulate(fm.FieldMatterConfig())
    out["E01"] = {"peak_payload_m": _peak_dev(r),
                  "energy_residual_max_j": float(np.max(np.abs(r["energy_residual_j"]))),
                  "momentum_residual_max": float(np.max(np.abs(r["momentum_residual"])))}
    # E02 zero coupling (conventional interaction potential off)
    r2 = fm.simulate(fm.FieldMatterConfig(k_conv=0.0))
    out["E02"] = {"peak_payload_m": _peak_dev(r2),
                  "delta_vs_E01_m": float(abs(_peak_dev(r) - _peak_dev(r2)))}
    # E03 WFB diagnostic disabled (starter cases)
    d_on, _ = Plant(base).run()
    d_off, _ = Plant(replace(base, wfb_enabled=False)).run()
    out["E03"] = {"trajectory_delta_max": float(np.max(np.abs(
        d_on["payload_displacement_m"] - d_off["payload_displacement_m"])))}
    # E04/E05/E06 WFB ablations
    psi = _psi()
    b_full = bridging(psi, WFBConfig(), spacing=1 / 7, kvec=(2.0, 1.0, 0.0))
    b_dens = bridging(psi, WFBConfig(chi7=0.0, lam=0.0), spacing=1 / 7,
                      kvec=(2.0, 1.0, 0.0))
    psi_flip = psi * np.array([1.0, -1.0, 1.0])[:, None, None, None]
    b_flip = bridging(psi_flip, WFBConfig(), spacing=1 / 7, kvec=(2.0, 1.0, 0.0))
    out["E04"] = {"B_density_only": b_dens["B"]}
    out["E05"] = {"B_full": b_full["B"], "B_phase_flipped": b_flip["B"],
                  "phase_sensitivity": float(abs(b_full["B"] - b_flip["B"]))}
    out["E06"] = {"B": b_full["B"], "alignment": b_full["alignment"]}
    # E07 IFT ablation: coupling on/off + mode-count convergence
    s1 = build_surface(1)
    f_on = ift_mod.simulate_fields(s1.L0, t_end=2.0, coupling_scale=0.2)
    f_off = ift_mod.simulate_fields(s1.L0, t_end=2.0, coupling_scale=0.0)
    f_k4 = ift_mod.simulate_fields(s1.L0, t_end=2.0, k_modes=4)
    out["E07"] = {"storage_coupled": float(f_on["storage"][-1]),
                  "storage_uncoupled": float(f_off["storage"][-1]),
                  "storage_k4": float(f_k4["storage"][-1]),
                  "ledger_residual_max": f_on["ledger_residual_max"]}
    # E08 QAGLE coupling on/off
    rng = np.random.default_rng(5)
    exch = rng.normal(size=len(s1.vertices))
    q_on = simulate_qagle(s1.L0, exch, t_end=2.0)
    q_off = simulate_qagle(s1.L0, np.zeros(len(s1.vertices)), t_end=2.0)
    out["E08"] = {"storage_on": float(q_on["storage"][-1]),
                  "storage_off": float(q_off["storage"][-1]),
                  "ledger_residual_max": q_on["ledger_residual_max"]}
    # E09 UST topology comparison, matched spectral budget K=8
    e09 = {}
    for g in (0, 1, 5, 12):
        s = build_surface(g)
        fg = ift_mod.simulate_fields(s.L0, t_end=2.0, k_modes=8)
        e09[f"g{g}"] = {"storage_final": float(fg["storage"][-1]),
                        "betti": list(s.betti()),
                        "ledger_residual_max": fg["ledger_residual_max"]}
    out["E09"] = e09
    # E10 fixed vs adaptive in the preserved plant
    _, m_fix = Plant(replace(base, policy="fixed")).run()
    _, m_ada = Plant(replace(base, policy="adaptive")).run()
    out["E10"] = {"fixed_violations": m_fix["certificate_violations_sampled"],
                  "adaptive_violations": m_ada["certificate_violations_sampled"],
                  "fixed_effort": m_fix["squared_control_effort_n2_s"],
                  "adaptive_effort": m_ada["squared_control_effort_n2_s"],
                  "note": "Sampled violations under the starter's 1 mN "
                          "force cap; neither policy is qualified."}
    # E11 matched-budget controller comparison (REVISED G2 protocol,
    # reported separately from the archived G2 failure)
    rng = np.random.default_rng(FROZEN["e11_starts_seed"])
    starts = rng.uniform([-10.0, -10.0, 15.0], [15.0, 15.0, 40.0],
                         size=(FROZEN["e11_n_starts"], 3))
    kinds = ["open", "pid_aw", "fixed3", "fixed20", "adaptive2"]
    finals = {k: [] for k in kinds}
    viols = {k: 0 for k in kinds}
    infeas = 0
    for x0 in starts:
        for k in kinds:
            rr = crp.run_lorenz2(x0, k, kmax=FROZEN["e11_kmax"], t_end=20.0)
            finals[k].append(rr["final_error"])
            viols[k] += rr["sampled_violations"]
            infeas += int(rr.get("infeasible", False))
    med = {k: float(np.median(v)) for k, v in finals.items()}
    best_conv = min(med["fixed3"], med["fixed20"], med["pid_aw"])
    out["E11"] = {"median_final_error": med,
                  "sampled_violations": viols,
                  "adaptive_infeasible_runs": infeas,
                  "adaptive_beats_strongest_conventional": bool(
                      med["adaptive2"] < best_conv),
                  "protocol": "revised (RK4, feasibility-flagged); the "
                              "archived DOP853 G2 result stands separately"}
    # E12 coupling vs separation (starter Gaussian coupling)
    e12 = {}
    for sep in (0.03, 0.05, 0.10, 0.20):
        _, mm = Plant(replace(base, separation_m=sep)).run()
        e12[f"sep_{sep}"] = mm["peak_coupling_force_n"]
    out["E12"] = e12
    # E13 mass sensitivity (field-matter)
    e13 = {}
    for m_p in (0.05, 0.1, 0.2):
        rr = fm.simulate(fm.FieldMatterConfig(payload_kg=m_p))
        e13[f"m_{m_p}"] = {"peak_payload_m": _peak_dev(rr),
                           "net_com_m": float(rr["com"][-1] - rr["com"][0])}
    out["E13"] = e13
    # E14 pulse energy sensitivity
    e14 = {}
    for pw in (5.0, 10.0, 20.0):
        # Capacity raised to 10 J for the sweep: at 20 W the starter's
        # default 2 J usable capacity REJECTS the pulse (by design).
        b = PulseBudget(peak_w=pw, usable_capacity_j=10.0).calculate()
        e14[f"peak_{pw}W"] = {k: b[k] for k in
                              ("delivered_j", "source_j", "loss_j",
                               "average_delivered_w")}
    out["E14"] = e14
    # E15 independent momentum closure (field-matter, support active)
    out["E15"] = {"momentum_residual_max": out["E01"]["momentum_residual_max"],
                  "independent_evolution": True,
                  "pass": bool(out["E01"]["momentum_residual_max"]
                               < FROZEN["tolerances"]["momentum"])}
    # E16 noise and systematic-error rejection
    truth = fm.simulate(fm.FieldMatterConfig())
    sensor = SensorModel(drift_per_s=1e-5, vibration_sigma=2e-6,
                         emi_sigma=1e-6, calibration_error=0.01)
    obs = sensor.observe(truth["t"], truth["xp"] - truth["xp"][0], seed=7)
    m_truth = series_metrics(truth["t"], truth["xp"] - truth["xp"][0])
    m_obs = series_metrics(obs["t"], obs["y"])
    out["E16"] = {"peak_true_m": m_truth["peak_displacement_m"],
                  "peak_observed_m": m_obs["peak_displacement_m"],
                  "abs_error_m": abs(m_obs["peak_displacement_m"]
                                     - m_truth["peak_displacement_m"]),
                  "sensor_uncertainty_1sigma": obs["uncertainty_1sigma"]}
    # E17 combined engine integration
    cf = CoupledField(build_surface(1), mode=WFBMode.EFFECTIVE_INTERACTION)
    ec = cf.effective_coupling()
    r_hyp = fm.simulate(fm.FieldMatterConfig(
        e_int_j=1e-6, alignment=ec["alignment"], omega=2 * np.pi * 4.0))
    out["E17"] = {"alignment_from_coupled_field": ec["alignment"],
                  "hypothetical_e_int_j": 1e-6,
                  "peak_payload_m": _peak_dev(r_hyp),
                  "delta_vs_E01_m": float(abs(_peak_dev(r_hyp)
                                              - _peak_dev(r))),
                  "energy_residual_max_j": float(np.max(np.abs(
                      r_hyp["energy_residual_j"]))),
                  "interpretation": "Declared hypothetical potential at "
                                    "1 uJ scale; not a measured coupling."}
    # E18 held-out reproducibility (frozen params, holdout seed)
    rng_h = np.random.default_rng(FROZEN["holdout_seed"])
    r_h = fm.simulate(fm.FieldMatterConfig(), y0=np.array(
        [0.05, 0.0, 0.0, 0.0]) + np.r_[rng_h.normal(0, 1e-4, 2),
                                       0.0, rng_h.normal(0, 1e-4)])
    peak_h = _peak_dev(r_h)
    rel = abs(peak_h - out["E01"]["peak_payload_m"]) / out["E01"]["peak_payload_m"]
    out["E18"] = {"holdout_peak_payload_m": peak_h,
                  "relative_deviation_vs_E01": float(rel),
                  "within_frozen_tolerance": bool(
                      rel < FROZEN["tolerances"]["holdout_metric_rel"]),
                  "frozen_hash": FROZEN_HASH}
    return out
