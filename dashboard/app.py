"""SFTS-0.2 research dashboard (Streamlit). SIMULATION ONLY.

Fifteen views per the SFTS-0.2 directive. Every number comes from a
live engine run in this process or from the recorded campaign/gate
artifacts — no mocked metrics. Hypothetical quantities are labeled
HYPOTHETICAL; the scaling calculator is labeled THEORETICAL and never
presents a travel velocity as a capability.
Run:  streamlit run dashboard/app.py
"""

import json
import sys
from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import streamlit as st

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from sfts0.model import Config, Plant  # noqa: E402
from sfts0.plant import ExtendedPlant, thermal_profile  # noqa: E402
from sfts0 import field_matter as fm  # noqa: E402
from sfts0.wfb import WFBConfig, bridging, h_of_psi, tensor_field  # noqa: E402
from sfts0.ust_hrm import build_surface  # noqa: E402
from sfts0.ift import simulate_fields  # noqa: E402
from sfts0.qagle import simulate_qagle  # noqa: E402
from sfts0 import crp  # noqa: E402
from sfts0.pulse import PulseBudget  # noqa: E402
from sfts0.cqeb import CQEBBank  # noqa: E402
from sfts0.metrology import SensorModel, phase_coherence, series_metrics  # noqa: E402
from sfts0.sfts_scaling import ScalingSpec, scaling_budget  # noqa: E402
from sfts0.experiments import g0_checks  # noqa: E402

st.set_page_config(page_title="SFTS-0.2 Research Laboratory", layout="wide")
st.warning("SIMULATION ONLY — no hardware is connected or controlled. "
           "All values are SIMULATED unless labeled MEASUREMENT RECORD. "
           "Hypothetical couplings are labeled HYPOTHETICAL.")
st.title("SFTS-0.2 — Coupled Field Interaction & Metrology Laboratory")

ROOT = Path(__file__).resolve().parent.parent
GATES_DIR = ROOT / "results" / "gates"
CAMPAIGN = ROOT / "results" / "campaign" / "campaign.json"


def load_json(p: Path):
    return json.loads(p.read_text()) if p.exists() else None


@st.cache_data(show_spinner=False)
def run_plant(drive_factor: float, separation: float, noise: float):
    cfg = replace(Config(duration_s=4.0), drive_hz=4.0 * drive_factor,
                  separation_m=separation)
    return ExtendedPlant(cfg, noise_n_rms=noise).run()


@st.cache_data(show_spinner=False)
def run_fm(e_int: float, alignment: float, payload: float):
    cfg = fm.FieldMatterConfig(e_int_j=e_int, alignment=alignment,
                               payload_kg=payload, omega=2 * np.pi * 4.0)
    return fm.simulate(cfg)


@st.cache_data(show_spinner=False)
def run_wfb(phi: float, kx: float):
    ax = np.linspace(0.0, 1.0, 10)
    gx, gy, gz = np.meshgrid(ax, ax, ax, indexing="ij")
    env = np.exp(-((gx - .5) ** 2 + (gy - .5) ** 2 + (gz - .5) ** 2) / 0.08)
    psi = np.array([env * np.exp(1j * p) for p in (0.0, 0.9, 2.1)])
    out = bridging(psi, WFBConfig(), spacing=1 / 9, kvec=(kx, 1.0, 0.0), phi=phi)
    h = h_of_psi(psi, WFBConfig())
    T = tensor_field(h.shape, 1 / 9, kvec=(kx, 1.0, 0.0), phi=phi)
    return out, h, T


@st.cache_data(show_spinner=False)
def run_fields(g: int):
    s = build_surface(g)
    ift = simulate_fields(s.L0, t_end=4.0)
    qag = simulate_qagle(s.L0, np.zeros(len(s.vertices)), t_end=4.0)
    return s, ift, qag


@st.cache_data(show_spinner=False)
def run_crp(kind: str, start_idx: int):
    starts = [np.array(x, float) for x in
              ([1, 1, 1], [-8, 7, 25], [12, -5, 35], [3, 4, 20])]
    return crp.run_lorenz(starts[start_idx], kind)


VIEWS = ["1 Overview", "2 Resonator Lab", "3 WFB Visualizer",
         "4 Phase & Spectral", "5 IFT Monitor", "6 QAGLE Dynamics",
         "7 HRM Manifold", "8 CRP & Controllers", "9 CQEB Energy",
         "10 Force & Displacement", "11 Conservation Monitor",
         "12 Campaign & Ablation", "13 Metrology & Uncertainty",
         "14 Validation & Failure Log", "15 Scaling Calculator"]
view = st.sidebar.radio("View", VIEWS)

if view == VIEWS[0]:
    st.subheader("Mission & research overview (SIMULATED)")
    st.write("Question under test: do phase-sensitive field interactions "
             "produce any reproducible advantage beyond calibrated "
             "conventional models? The conventional plant is the "
             "reference; hypothetical couplings are declared potentials "
             "with recoverable conventional limits, never measured "
             "constants. Deposited starter results preserved; CRP v2.0 "
             "archive verified 46/46 SHA-256 and rerun-matched.")
    g0, g2 = load_json(GATES_DIR / "g0.json"), load_json(GATES_DIR / "g2.json")
    camp = load_json(CAMPAIGN)
    rows = [("G0 mathematical integrity", "PASS" if g0 and g0["pass"] else "—"),
            ("G1 conventional recovery", "RUN — in-plant controllers NOT qualified (sampled violations)"),
            ("G2 control qualification (archived protocol)",
             ("FAIL (retained)" if g2 and not g2["verdict_proposed_threshold"] else "—")),
            ("G2 revised protocol (E11)",
             ("RUN" if camp else "—")),
            ("G3 physical validation", "DISABLED — no physical evidence"),
            ("G4 scaling / G5 flight", "DISABLED")]
    st.table({"Gate": [r[0] for r in rows], "Status": [r[1] for r in rows]})

elif view == VIEWS[1]:
    st.subheader("Virtual resonator laboratory — preserved plant, live run")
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

elif view == VIEWS[2]:
    st.subheader("Waveform Bridging visualizer — diagnostic layer")
    phi = st.slider("Tensor phase phi (rad)", 0.0, 6.283, 0.0, 0.05)
    kx = st.slider("Wave number kx", 0.0, 6.0, 2.0, 0.1)
    out, h, T = run_wfb(phi, kx)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
    ax[0].imshow(T[:, :, 5], cmap="viridis"); ax[0].set_title("Tensor T (mid-plane)")
    ax[1].imshow(h[:, :, 5], cmap="magma"); ax[1].set_title("Hybridization h(u) (mid-plane)")
    st.pyplot(fig)
    st.metric("B (diagnostic)", f"{out['B']:.6g}")
    st.metric("Bounded alignment [-1, 1]", f"{out['alignment']:.4f}")
    st.info("Mode: diagnostic_only. B never enters an equation of motion "
            "(G0 trajectory delta exactly 0).")

elif view == VIEWS[3]:
    st.subheader("Phase & spectral analysis")
    out, m = run_plant(1.0, 0.05, 0.0)
    coh = phase_coherence(out["time_s"], out["payload_displacement_m"], 4.0)
    st.metric("Phase coherence at 4 Hz drive", f"{coh:.4f}")
    s = build_surface(1)
    ev = np.linalg.eigvalsh(s.L0)
    fig, ax = plt.subplots(figsize=(8, 2.8))
    ax.plot(ev[:40], "o", ms=3); ax.set_title("UST L0 spectrum (g=1), first 40")
    st.pyplot(fig)

elif view == VIEWS[4]:
    st.subheader("IFT ten-field monitor")
    g = st.selectbox("Surface genus", [0, 1, 5, 12], index=1)
    s, ift, qag = run_fields(g)
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.plot(ift["t"], ift["storage"], label="IFT quadratic storage")
    ax.legend(); ax.set_title("Ten-field reduced spectral model (not measured forces)")
    st.pyplot(fig)
    st.write(f"Ledger residual: {ift['ledger_residual_max']:.3g} · "
             f"modes K={ift['k_modes']} · fields: {', '.join(ift['field_names'])}")

elif view == VIEWS[5]:
    st.subheader("QAGLE order-parameter dynamics (effective field)")
    g = st.selectbox("Surface genus", [0, 1, 5, 12], index=1, key="qg")
    s, ift, qag = run_fields(g)
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.plot(qag["t"], qag["storage"], label="QAGLE storage (separate ledger)")
    ax.legend(); ax.set_title("psi is an effective order parameter, not a quantum state")
    st.pyplot(fig)
    st.write(f"Ledger residual: {qag['ledger_residual_max']:.3g} · "
             f"equilibrium residual: {qag['equilibrium_residual']:.3g}")

elif view == VIEWS[6]:
    st.subheader("HRM manifold — topological checks")
    g = st.selectbox("Genus g", [0, 1, 5, 12], index=1, key="hg")
    s = build_surface(g)
    chk = s.checks()
    st.table({"Check": list(chk), "Value": [str(v) for v in chk.values()]})
    st.info("Internal manifold coordinates are topological model "
            "coordinates, not additional physical spatial dimensions.")

elif view == VIEWS[7]:
    st.subheader("CRP stability & controller comparison")
    kind = st.selectbox("Controller", list(crp.CONTROLLERS), index=4)
    idx = st.selectbox("Archive start", [0, 1, 2, 3], index=0)
    r = run_crp(kind, idx)
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.semilogy(r["time"], np.maximum(r["trajectory_error"], 1e-12))
    ax.set_title(f"Distance to target — {kind}")
    st.pyplot(fig)
    st.write(f"Final error: {r['final_error']:.4g} · effort: "
             f"{r['control_effort']:.4g} · max required gain: "
             f"{r['max_required_gain']:.4g} · max gain used: "
             f"{r['max_gain_used']:.4g} · sampled violations: "
             f"{r['sampled_violations']} (reported, never hidden)")
    camp = load_json(CAMPAIGN)
    if camp:
        st.write("E11 revised-protocol comparison (matched budgets):")
        st.json(camp["E11"])

elif view == VIEWS[8]:
    st.subheader("Virtual CQEB energy management")
    c1, c2, c3 = st.columns(3)
    pp = c1.slider("Simulated peak (W)", 1.0, 20.0, 10.0, 1.0)
    tau = c2.slider("Pulse duration (s)", 0.01, 1.0, 0.1, 0.01)
    eta = c3.slider("Charge efficiency", 0.50, 1.0, 0.90, 0.01)
    try:
        b = PulseBudget(peak_w=pp, duration_s=tau, charge_eff=eta,
                        usable_capacity_j=10.0).calculate()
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
    bank = CQEBBank()
    bank.charge(); bank.discharge()
    st.write(f"Bank demo (default budget): stored {bank.stored_j:.3g} J · "
             f"delivered total {bank.delivered_total_j:.3g} J · "
             f"balance residual {bank.balance_residual_j():.3g} J · "
             f"sink rise {bank.sink_rise_k:.3g} K · "
             f"repetition rate {bank.repetition_rate_hz:.3g} Hz")

elif view == VIEWS[9]:
    st.subheader("Force & displacement — field-matter engine (independent bodies)")
    c1, c2, c3 = st.columns(3)
    ei = c1.slider("HYPOTHETICAL E_int (uJ)", 0.0, 5.0, 0.0, 0.1) * 1e-6
    al = c2.slider("Alignment a in [-1, 1]", -1.0, 1.0, 0.0, 0.05)
    mp = c3.slider("Payload mass (kg)", 0.05, 0.20, 0.10, 0.01)
    r = run_fm(ei, al, mp)
    scrub = st.slider("Playback time (s)", 0.0, 4.0, 0.0, 0.02)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
    ax[0].plot(r["t"], r["xp"] * 1e3, label="payload (mm)")
    ax[0].plot(r["t"], r["xr"] * 1e3, label="reaction (mm)")
    ax[0].axvline(scrub, color="k", lw=0.8)
    ax[0].legend(); ax[0].set_title("Independent body displacements")
    ax[1].plot(r["t"], r["momentum"], label="total momentum")
    ax[1].plot(r["t"], r["com"], label="CoM")
    ax[1].legend(); ax[1].set_title("Momentum & center of mass")
    st.pyplot(fig)
    mm = series_metrics(r["t"], r["xp"] - r["xp"][0])
    st.write(f"Peak payload displacement: {mm['peak_displacement_m']:.4g} m · "
             f"net: {mm['net_displacement_m']:.4g} m · "
             f"energy residual: {np.max(np.abs(r['energy_residual_j'])):.3g} J · "
             f"momentum residual: {np.max(np.abs(r['momentum_residual'])):.3g}")
    if ei > 0:
        st.warning("HYPOTHETICAL interaction active: E_int is a declared "
                   "analyst-chosen energy scale, not a measured constant.")

elif view == VIEWS[10]:
    st.subheader("Conservation-law monitor")
    r = run_fm(0.0, 0.0, 0.10)
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.plot(r["t"], r["energy_residual_j"], label="energy ledger residual (J)")
    ax.plot(r["t"], r["momentum_residual"], label="momentum ledger residual")
    ax.legend(); ax.set_title("Residuals vs independently integrated channels")
    st.pyplot(fig)
    out, m = run_plant(1.0, 0.05, 0.0)
    st.write(f"Field-matter: E residual {np.max(np.abs(r['energy_residual_j'])):.3g} J, "
             f"P residual {np.max(np.abs(r['momentum_residual'])):.3g} · "
             f"Preserved plant: E residual {m['max_energy_residual_j']:.3g} J")

elif view == VIEWS[11]:
    st.subheader("Experimental campaign & ablation (E01-E18)")
    camp = load_json(CAMPAIGN)
    if camp:
        st.write(f"Frozen protocol hash: `{camp['frozen_hash'][:16]}...`")
        for key in sorted(k for k in camp if k.startswith("E")):
            with st.expander(key):
                st.json(camp[key])
    else:
        st.info("Campaign not run yet: python -m sfts0.cli campaign")

elif view == VIEWS[12]:
    st.subheader("Metrology & uncertainty")
    r = run_fm(0.0, 0.0, 0.10)
    sensor = SensorModel(drift_per_s=1e-5, vibration_sigma=2e-6,
                         emi_sigma=1e-6, calibration_error=0.01)
    obs = sensor.observe(r["t"], r["xp"], seed=7)
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.plot(r["t"], r["xp"] * 1e6, label="simulated truth (um)")
    ax.plot(obs["t"], obs["y"] * 1e6, label="synthetic observation (um)", alpha=0.7)
    ax.legend(); ax.set_title("Truth vs synthetic sensor (drift/vibration/EMI/calibration)")
    st.pyplot(fig)
    st.write(f"Sensor 1-sigma uncertainty: {obs['uncertainty_1sigma']:.3g} m · "
             f"kind: {obs['kind']} (not a physical measurement)")

elif view == VIEWS[13]:
    st.subheader("Validation gates & failure log")
    st.json(g0_checks())
    fl = ROOT / "docs" / "FAILURE_LOG.md"
    if fl.exists():
        st.text(fl.read_text()[:6000])

elif view == VIEWS[14]:
    st.subheader("Theoretical SFTS v3.0 scaling calculator")
    st.warning("THEORETICAL — proposed architecture numbers only. "
               "Electrical pulse power is not demonstrated transit "
               "performance; no travel velocity is displayed.")
    c1, c2 = st.columns(2)
    mw = c1.slider("Continuous generation (MW)", 50.0, 100.0, 75.0, 1.0)
    ps = c2.slider("Pulse duration (s)", 0.01, 1.0, 0.1, 0.01)
    b = scaling_budget(ScalingSpec(continuous_mw=mw, pulse_s=ps))
    st.table({"Quantity": ["Delivered per pulse (J)", "Source per pulse (J)",
                           "Recharge (s)", "Cycle (s)",
                           "Average delivered (W)", "Peak/average ratio"],
              "Value": [f"{b[k]:.4g}" for k in
                        ("delivered_j_per_pulse", "source_j_per_pulse",
                         "recharge_s", "cycle_s", "average_delivered_w",
                         "peak_to_average_ratio")]})
