"""Acceptance-gate experiment runners (G0, G1, G2 — simulation only).

G3 (physical measurement records) is not implemented as a claim path:
it exists only as the metrology import + residual-accounting scaffold,
and no result in this package is physical evidence. G4/G5 are disabled.
"""

from __future__ import annotations

import numpy as np

from .model import ResonatorConfig, baseline_case, simulate
from .plant import PlantConfig, simulate_plant
from . import crp


def g0_checks() -> dict:
    out = {}
    r = simulate_plant(PlantConfig(), t_end=1.0, n=1001)
    out["energy_residual_max_j"] = float(np.max(np.abs(r["energy_residual_j"])))
    out["momentum_drift_max"] = float(np.max(np.abs(r["momentum"] - r["momentum"][0])))
    out["zero_coupling_x2_max"] = baseline_case("zero_coupling_null")["observable"]
    out["wfb_diagnostic_motion_delta"] = baseline_case("phase_on_off")["observable"]
    # Symmetry: swapping the two identical resonators mirrors the motion.
    y0 = np.array([0.01, 0.0, -0.004, 0.0, 0.0, 0.0])
    a = simulate(ResonatorConfig(drive_amplitude=0.0), y0=y0, t_end=1.0)
    b = simulate(ResonatorConfig(drive_amplitude=0.0),
                 y0=np.array([-0.004, 0.0, 0.01, 0.0, 0.0, 0.0]), t_end=1.0)
    out["symmetry_max_dev"] = float(max(
        np.max(np.abs(a["y"][0] - b["y"][2])), np.max(np.abs(a["y"][2] - b["y"][0]))))
    # Solver refinement: coarse vs fine tolerance on the same plant.
    lo = simulate(ResonatorConfig(), t_end=1.0, rtol=1e-7)
    hi = simulate(ResonatorConfig(), t_end=1.0, rtol=1e-10)
    out["solver_refinement_max_dev"] = float(np.max(np.abs(lo["y"] - hi["y"])))
    out["pass"] = bool(
        out["energy_residual_max_j"] < 1e-5
        and out["momentum_drift_max"] < 1e-7
        and out["zero_coupling_x2_max"] < 1e-10
        and out["wfb_diagnostic_motion_delta"] == 0.0
        and out["symmetry_max_dev"] < 1e-7
        and out["solver_refinement_max_dev"] < 1e-5)
    return out


def g1_comparisons() -> dict:
    """Conventional-model comparisons with blinded analysis labels.
    The unblinding map is returned separately from the metrics."""
    base = ResonatorConfig()
    conditions = {}
    for tag, hz in (("f0.8", 0.8), ("f1.0", 1.0), ("f1.25", 1.25)):
        cfg = ResonatorConfig(drive_hz=base.resonance_hz * hz)
        r = simulate(cfg)
        conditions[f"detune_{tag}"] = float(np.max(np.abs(r["y"][0][-500:])))
    for d in (0.05, 0.10, 0.20, 0.40):
        conditions[f"separation_{d}"] = ResonatorConfig(separation_m=d).coupling_k
    rng = np.random.default_rng(99)
    blinded, unblind = {}, {}
    for i, (name, val) in enumerate(sorted(conditions.items())):
        bid = f"cond_{i:02d}"
        blinded[bid] = {"observable": val}
        unblind[bid] = name
    # Nulls: drive off + noise on -> response must be attributable to the
    # ledgered noise work alone (no hidden drive).
    null_run = simulate_plant(PlantConfig(noise_n_rms=0.005), t_end=1.0, n=1001)
    return {"blinded_metrics": blinded, "unblind": unblind,
            "noise_null_max_response_m": float(np.max(np.abs(null_run["y"][0]))),
            "noise_null_work_j": float(null_run["noise_work_j"][-1]),
            "known_model_first": True}


def _paired_stats(ref: np.ndarray, test: np.ndarray, *, seed: int = 5,
                  n_boot: int = 2000) -> dict:
    frac = (ref - test) / np.maximum(ref, 1e-12)
    rng = np.random.default_rng(seed)
    meds = [float(np.median(rng.choice(frac, size=len(frac), replace=True)))
            for _ in range(n_boot)]
    lo, hi = np.percentile(meds, [2.5, 97.5])
    return {"paired_median_improvement": float(np.median(frac)),
            "ci95": [float(lo), float(hi)], "n_pairs": int(len(frac))}


def g2_crp_comparison(*, n_starts: int = 24, seed: int = 2026,
                      kmax: float = 20.0) -> dict:
    """Matched-budget controller comparison on held-out starts (seeds
    disjoint from the archive's six). Verdict uses the directive's
    proposed threshold and reports certificate violations in full."""
    rng = np.random.default_rng(seed)
    starts = rng.uniform([-10.0, -10.0, 15.0], [15.0, 15.0, 40.0],
                         size=(n_starts, 3))
    results = {k: [] for k in crp.CONTROLLERS}
    for x0 in starts:
        for kind in crp.CONTROLLERS:
            results[kind].append(crp.run_lorenz(x0, kind, kmax=kmax,
                                                rtol=1e-8))
    final = {k: np.array([r["final_error"] for r in v])
             for k, v in results.items()}
    stats_pid = _paired_stats(final["pid"], final["adaptive"])
    stats_f3 = _paired_stats(final["fixed3"], final["adaptive"])
    violations = {k: int(sum(r["sampled_violations"] for r in v))
                  for k, v in results.items()}
    feasible = bool(all(r["feasible_at_cap"] for r in results["adaptive"]))
    verdict = bool(
        stats_pid["paired_median_improvement"] >= 0.10
        and stats_pid["ci95"][0] > 0
        and stats_f3["paired_median_improvement"] >= 0.10
        and stats_f3["ci95"][0] > 0
        and feasible)
    return {"n_starts": n_starts, "seed": seed, "kmax": kmax,
            "median_final_error": {k: float(np.median(v))
                                   for k, v in final.items()},
            "adaptive_vs_pid": stats_pid, "adaptive_vs_fixed3": stats_f3,
            "sampled_certificate_violations": violations,
            "adaptive_feasible_at_cap_all_starts": feasible,
            "verdict_proposed_threshold": verdict,
            "note": "Sampled certificate checks are not all-time proofs; "
                    "violations are reported, never hidden."}
