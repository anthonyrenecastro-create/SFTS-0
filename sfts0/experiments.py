"""Acceptance-gate experiment runners (G0, G1, G2 — simulation only).

Built on the PRESERVED starter plant (`sfts0.model`) and its six
cases. G3 (physical measurement records) exists only as the metrology
import + residual-accounting scaffold; nothing here is physical
evidence. G4/G5 are disabled.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from .model import Config, Plant
from .plant import ExtendedPlant
from . import crp

CASE_NAMES = ("baseline", "null_coupling", "diagnostic_off", "phase_pi",
              "fixed_control", "adaptive_control")


def starter_case(name: str, base: Config | None = None) -> Config:
    base = base or Config()
    return {
        "baseline": base,
        "null_coupling": replace(base, coupling_n_m=0.0),
        "diagnostic_off": replace(base, wfb_enabled=False),
        "phase_pi": replace(base, initial_phase_rad=np.pi),
        "fixed_control": replace(base, policy="fixed"),
        "adaptive_control": replace(base, policy="adaptive"),
    }[name]


def g0_checks() -> dict:
    """Analytic nulls, ledgers, refinement — on the preserved plant."""
    out = {}
    data, metrics = Plant(Config()).run()
    out["energy_residual_max_j"] = metrics["max_energy_residual_j"]
    # Momentum in the starter plant is an ALGEBRAIC reconstruction from
    # the separation coordinate (labeled, not independent evidence).
    out["momentum_reconstruction_max"] = metrics[
        "max_reconstructed_momentum_residual"]
    out["momentum_kind"] = "ALGEBRAIC"
    null_data, null_metrics = Plant(starter_case("null_coupling")).run()
    out["zero_coupling_peak_payload_m"] = null_metrics[
        "peak_payload_displacement_m"]
    # Diagnostic on/off: the WFB diagnostic is never evaluated in the
    # dynamics, so trajectories must be bit-identical; only the
    # diagnostic channel itself changes (to exactly zero).
    off_data, _ = Plant(starter_case("diagnostic_off")).run()
    out["wfb_diagnostic_motion_delta"] = float(np.max(np.abs(
        data["payload_displacement_m"] - off_data["payload_displacement_m"])))
    out["wfb_diagnostic_off_max"] = float(np.max(np.abs(
        off_data["wfb_diagnostic"])))
    # Solver refinement on the preserved plant.
    lo, _ = Plant(replace(Config(), rtol=1e-7, atol=1e-10)).run()
    hi, _ = Plant(replace(Config(), rtol=1e-10, atol=1e-13)).run()
    out["solver_refinement_max_dev"] = float(np.max(np.abs(
        lo["payload_displacement_m"] - hi["payload_displacement_m"])))
    out["pass"] = bool(
        out["energy_residual_max_j"] < 1e-6
        and out["zero_coupling_peak_payload_m"] < 1e-9
        and out["wfb_diagnostic_motion_delta"] == 0.0
        and out["wfb_diagnostic_off_max"] == 0.0
        and out["solver_refinement_max_dev"] < 1e-6)
    return out


def g1_comparisons() -> dict:
    """The starter's six cases as the G1 comparison set (known-model
    predictions evaluated first), with blinded analysis labels, plus a
    noise null on the extended plant."""
    metrics = {}
    for name in CASE_NAMES:
        _, m = Plant(starter_case(name)).run()
        metrics[name] = m
    blinded, unblind = {}, {}
    for i, name in enumerate(sorted(metrics)):
        bid = f"cond_{i:02d}"
        blinded[bid] = {
            "peak_payload_displacement_m": metrics[name][
                "peak_payload_displacement_m"],
            "max_energy_residual_j": metrics[name]["max_energy_residual_j"],
            "certificate_violations_sampled": metrics[name][
                "certificate_violations_sampled"],
        }
        unblind[bid] = name
    null_out, null_m = ExtendedPlant(
        replace(Config(), drive_n=0.0), noise_n_rms=0.005).run()
    return {"blinded_metrics": blinded, "unblind": unblind,
            "full_metrics": metrics,
            "noise_null_peak_payload_m": null_m[
                "peak_payload_displacement_m"],
            "noise_null_work_j": null_m["noise_work_total_j"],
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
    """Matched-budget controller comparison on held-out Lorenz starts
    (the CRP archive benchmark plant; seeds disjoint from the
    archive's six). Verdict uses the directive's proposed threshold
    and reports certificate violations in full."""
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
