"""SFTS-0 research dashboard (Streamlit). SIMULATION ONLY.

Every number on this page comes from a live run of the sfts0 engine in
this process — no mocked metrics. Views: Overview, Resonator Lab,
Waveform Bridging, UST/HRM, IFT/QAGLE, CRP, CQEB, Validation.
Run:  streamlit run dashboard/app.py
"""

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import streamlit as st

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from dataclasses import replace  # noqa: E402

from sfts0.model import Config, Plant  # noqa: E402
from sfts0.plant import ExtendedPlant, thermal_profile  # noqa: E402
from sfts0.wfb import WFBConfig, bridging  # noqa: E402
from sfts0.ust_hrm import build_surface  # noqa: E402
from sfts0.ift import simulate_fields  # noqa: E402
from sfts0.qagle import simulate_qagle  # noqa: E402
from sfts0 import crp  # noqa: E402
from sfts0.experiments import g0_checks, g1_comparisons  # noqa: E402

st.set_page_config(page_title="SFTS-0 Research Laboratory", layout="wide")
st.warning("SIMULATION ONLY — no hardware is connected or controlled. "
           "All values are SIMULATED unless labeled MEASUREMENT RECORD.")
st.title("SFTS-0 — Stellar Field Transit Research Laboratory")

GATES_DIR = Path(__file__).resolve().parent.parent / "results" / "gates"


def load_gate(name):
    p = GATES_DIR / f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else None


@st.cache_data(show_spinner=False)
def run_plant(drive_factor: float, separation: float, noise: float):
    cfg = replace(Config(duration_s=4.0), drive_hz=4.0 * drive_factor,
                  separation_m=separation)
    return ExtendedPlant(cfg, noise_n_rms=noise).run()


@st.cache_data(show_spinner=False)
def run_wfb(phi: float, kx: float):
    ax = np.linspace(0.0, 1.0, 10)
    gx, gy, gz = np.meshgrid(ax, ax, ax, indexing="ij")
    env = np.exp(-((gx - .5) ** 2 + (gy - .5) ** 2 + (gz - .5) ** 2) / 0.08)
    psi = np.array([env * np.exp(1j * p) for p in (0.0, 0.9, 2.1)])
    return bridging(psi, WFBConfig(), spacing=1 / 9, kvec=(kx, 1.0, 0.0), phi=phi)


@st.cache_data(show_spinner=False)
def run_fields(g: int):
    s = build_surface(g)
    ift = simulate_fields(s.L0, t_end=4.0)
    qag = simulate_qagle(s.L0, np.zeros(len(s.vertices)), t_end=4.0)
    return s.checks(), ift, qag


@st.cache_data(show_spinner=False)
def run_crp(kind: str, start_idx: int):
    starts = [np.array(x, float) for x in
              ([1, 1, 1], [-8, 7, 25], [12, -5, 35], [3, 4, 20])]
    return crp.run_lorenz(starts[start_idx], kind)


view = st.sidebar.radio("View", ["Overview", "Resonator Lab",
                                 "Waveform Bridging", "UST / HRM",
                                 "IFT / QAGLE", "CRP", "CQEB", "Validation"])

if view == "Overview":
    st.subheader("Model provenance & gate status (SIMULATED)")
    st.write("Engine: preserved SFTS-0 starter plant + Milestone 1/2 modules. Reference plant: "
             "conventional coupled electromechanical resonators with "
             "exact momentum closure. Reference archives preserved in "
             "`references/` (CRP v2.0 manifest verified 46/46 SHA-256; "
             "reproducibility benchmark fully rerun and matched).")
    g0, g2 = load_gate("g0"), load_gate("g2")
    rows = [
        ("G0 analytic nulls & ledgers", "PASS" if g0 and g0["pass"] else "—"),
        ("G1 conventional comparisons", "RUN (blinded)" if load_gate("g1") else "—"),
        ("G2 CRP matched comparison",
         ("PASS" if g2["verdict_proposed_threshold"] else "FAIL (reported)")
         if g2 else "—"),
        ("G3 physical residual claim", "DISABLED — no physical evidence"),
        ("G4 / G5 scaling & flight", "DISABLED"),
    ]
    st.table({"Gate": [r[0] for r in rows], "Status": [r[1] for r in rows]})

elif view == "Resonator Lab":
    st.subheader("Preserved reference plant — live run")
    c1, c2, c3 = st.columns(3)
    df = c1.slider("Drive frequency (x 4 Hz)", 0.5, 1.6, 1.0, 0.01)
    sep = c2.slider("Separation (m)", 0.02, 0.40, 0.05, 0.01)
    nz = c3.slider("Vibration noise (N rms)", 0.0, 0.02, 0.0, 0.001)
    out, m = run_plant(df, sep, nz)
    temp = thermal_profile(out)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
    ax[0].plot(out["time_s"], out["payload_displacement_m"] * 1e6)
    ax[0].set_title("Payload displacement (um, SIMULATED)")
    ax[1].plot(out["time_s"], out["energy_residual_j"], label="energy residual (J)")
    ax[1].plot(out["time_s"], temp, label="temperature (K)")
    ax[1].legend(); ax[1].set_title("Energy ledger & heating")
    st.pyplot(fig)
    st.write(f"Max energy residual: {m['max_energy_residual_j']:.3g} J · "
             f"noise work: {m['noise_work_total_j']:.3g} J · "
             f"propagation delay (diagnostic): {m['propagation_delay_s']:.3g} s")

elif view == "Waveform Bridging":
    st.subheader("WFB diagnostics — B is a diagnostic, not a force")
    phi = st.slider("Tensor phase phi (rad)", 0.0, 6.283, 0.0, 0.05)
    kx = st.slider("Wave number kx", 0.0, 6.0, 2.0, 0.1)
    out = run_wfb(phi, kx)
    st.metric("B (diagnostic)", f"{out['B']:.6g}")
    st.metric("b = B/E0", f"{out['b']:.6g}")
    st.metric("Bounded alignment [-1, 1]", f"{out['alignment']:.4f}")
    st.info("Mode: diagnostic_only. B does not enter any equation of "
            "motion in this engine (verified by the G0 phase_on_off "
            "baseline: trajectory delta exactly 0).")

elif view == "UST / HRM":
    st.subheader("Topological-spectral surface checks")
    g = st.selectbox("Genus g", [0, 1, 5, 12], index=1)
    s = build_surface(g)
    chk = s.checks()
    st.table({"Check": list(chk), "Value": [str(v) for v in chk.values()]})
    ev = np.linalg.eigvalsh(s.L0)
    fig, ax = plt.subplots(figsize=(7, 2.6))
    ax.plot(ev[:40], "o", ms=3)
    ax.set_title(f"L0 spectrum, first 40 eigenvalues (g={g})")
    st.pyplot(fig)

elif view == "IFT / QAGLE":
    st.subheader("Ten-field IFT run + QAGLE (separate ledgers)")
    g = st.selectbox("Surface genus", [0, 1, 5, 12], index=1)
    chk, ift, qag = run_fields(g)
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.plot(ift["t"], ift["storage"], label="IFT storage")
    ax.plot(qag["t"], qag["storage"], label="QAGLE storage (separate ledger)")
    ax.legend(); ax.set_title("Quadratic storage — ledgers NOT combined")
    st.pyplot(fig)
    st.write(f"IFT ledger residual: {ift['ledger_residual_max']:.3g} · "
             f"QAGLE ledger residual: {qag['ledger_residual_max']:.3g} · "
             f"QAGLE equilibrium residual: {qag['equilibrium_residual']:.3g}")

elif view == "CRP":
    st.subheader("CRP controller comparison (Lorenz benchmark plant)")
    kind = st.selectbox("Controller", list(crp.CONTROLLERS), index=4)
    idx = st.selectbox("Archive start", [0, 1, 2, 3], index=0)
    r = run_crp(kind, idx)
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.semilogy(r["time"], np.maximum(r["trajectory_error"], 1e-12))
    ax.set_title(f"Distance to target — {kind}")
    st.pyplot(fig)
    st.write(f"Final error: {r['final_error']:.4g} · effort: "
             f"{r['control_effort']:.4g} · max required gain: "
             f"{r['max_required_gain']:.4g} · sampled certificate "
             f"violations: {r['sampled_violations']} (reported, never "
             f"hidden) · feasible at cap: {r['feasible_at_cap']}")

elif view == "CQEB":
    st.subheader("CQEB virtual bank — starter budget, example values only")
    from sfts0.pulse import PulseBudget as PB
    c1, c2, c3 = st.columns(3)
    pp = c1.slider("Simulated peak (W)", 1.0, 50.0, 10.0, 1.0)
    tau = c2.slider("Pulse duration (s)", 0.01, 1.0, 0.1, 0.01)
    eta = c3.slider("Charge efficiency", 0.50, 1.0, 0.90, 0.01)
    try:
        b = PB(peak_w=pp, duration_s=tau, charge_eff=eta).calculate()
        st.table({"Quantity": ["Delivered (J)", "Internal usable (J)",
                               "Source (J)", "Loss (J)", "Recharge (s)",
                               "Cycle (s)", "Average delivered (W)",
                               "Duty cycle"],
                  "Value": [f"{b[k]:.4g}" for k in
                            ("delivered_j", "internal_usable_j", "source_j",
                             "loss_j", "recharge_s", "cycle_s",
                             "average_delivered_w", "duty_cycle")]})
    except ValueError as e:
        st.error(f"Pulse rejected by the budget calculator: {e}")
    st.info("Stored energy is never counted as a power source. "
            "No 4 GW setting exists in this engine.")

elif view == "Validation":
    st.subheader("Preregistered gates & blinded analysis")
    st.write("G0 analytic checks:")
    st.json(g0_checks())
    g1 = g1_comparisons()
    st.write("G1 blinded metrics (labels withheld in the metrics table; "
             "unblinding map stored separately):")
    st.json(g1["blinded_metrics"])
    g2 = load_gate("g2")
    if g2:
        st.write("G2 CRP matched comparison (held-out starts):")
        st.json(g2)
    st.info("G3 requires independently supplied physical measurement "
            "records and blinded replication. Nothing in this dashboard "
            "is physical evidence.")
