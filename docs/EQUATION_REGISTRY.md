# Equation registry — SFTS-0.2

Every implemented equation, traced to its source. Precedence per the
master directive: SFTS v3.0 architecture; revised WFB; topological-
spectral UST; formalized CRP; QAGLE v1.1 / CRP v2.0 verified
implementations; the legacy twelve-equation Integrated CRP is
historical only and is NOT implemented.

| # | Equation | Source | Units | Assumptions | Implemented in | Verification |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | Plant oscillators: m q̈_i = -k_i q_i - k(r) q_j - c q̇_i + drive; k_i = m (2π f_i)² | Starter (deposited) | SI | Linear springs, viscous damping | `sfts0/model.py` (preserved) | Starter tests 9/9; deposited report reproduced exactly |
| 2 | Gaussian coupling k(r) = k0 exp(-r²/2L²); coupling force f_c = -k'(r) q1 q2 | Starter | N/m, N | Smooth separation-dependent coupling | `model.py` | E12 sweep |
| 3 | Support/reduced-mass r dynamics, μ = m_p m_r/(m_p+m_r) | Starter | kg | Two-body reduction; momentum ALGEBRAIC (labeled) | `model.py` | test_recoil; G0 |
| 4 | In-plant CRP: P from AᵀP+PA=-I; V=½eᵀPe; req. gain from ė drift + 2ρV; force/gain caps | Formalized CRP + starter | — | Sampled certificate only; NOT qualified (violations) | `model.py` | E10; G1 |
| 5 | WFB h(u) six terms: Σc_iq_i + μ4Σq_i² + r8Σ[sinh√(q_i+ε)-sinh√ε] + χΣq_i ln(q_i+ε) + χ7Σq_iq_j + Σλ_ij Re(u_i*u_j); q_i=|ψ_i|²/ρ0, u_i=ψ_i/√ρ0 | Revised WFB docx, boxed eq. | dimensionless | ε=1e-6; μ4=r8=0.05 illustrative, not measured | `sfts0/wfb.py` | Vacuum limit, common-phase invariance, quadrature convergence tests |
| 6 | Lumped surrogate h(u) with coefficients (1, .05, .05, .01, .02, phase .2) | Starter | dimensionless | Classical lumped surrogate, typed separately from #5 | `model.py hybridization` | Starter test_phase_and_global_phase |
| 7 | T_ijk(r,t) = A sin(k·r - Ωt + φ); B_ijk = E0 ρ0 ∫ T h dV [J-shaped diagnostic]; b = B/E0; bounded alignment | Revised WFB + directive §2 | J (diagnostic) | Diagnostic only; never a force | `sfts0/wfb.py` | G0 motion delta exactly 0 |
| 8 | Hodge: L0 = d0 d0ᵀ, L1 = d0ᵀd0 + d1 d1ᵀ, L2 = d1ᵀd1; d1 d0 = 0; Betti (1, 2g, 1); χ = 2-2g | UST PHC + reproducibility supplement | — | Closed orientable triangulated surface, g ∈ {0,1,5,12} | `sfts0/ust_hrm.py` | Archive topology results reproduced; per-genus checks |
| 9 | Spectral filter exp(-ℓ²L); harmonic projection; protected J_H | UST PHC | — | Combinatorial Laplacian = regression baseline | `ust_hrm.py`, `coupled_field.py` | Harmonic drift ~1e-16 in archive rerun |
| 10 | IFT: φ̇_i = -P_i(L0) φ_i + f_i + s_i + B_i u; P_i coefficients (0.12λ base; f0: 0.12(λ-0.4)²; f3/f6: +0.02λ²; f9: +0.01λ³); ten reaction functions | Formalized CRP §3 via verified archive code | dimensionless | Reduced spectral model (K modes); bounded tanh coupling | `sfts0/ift.py` | Archive field cases reproduced to all printed digits |
| 11 | QAGLE: ρ(λ)=0.12+0.1λ; drift = 0.3w - 0.8|w|²w + v, v = 0.15 tanh(x_Architect); hψ = 0.25λψ + Uᵀ(0.2|w|²w); ψ̇ = -ρψ + Uᵀdrift - i hψ | QAGLE v1.1 via verified archive code | dimensionless | Effective order parameter, NOT a quantum state; separate ledger | `sfts0/qagle.py` | Gauge-invariance test on covariant Dirichlet energy; ledger residual |
| 12 | CRP Lorenz: σ=10, ρ=28, β=8/3; target (√(β(ρ-1)), √(β(ρ-1)), ρ-1); req = max(0, e·f/|e|² + rate); u = -min(kmax, req) e; V = ½eᵀPe, sampled dV/dt ≤ -2ρV check | CRP v2.0 archive (verified) | dimensionless | Sampled checks are not all-time proofs | `sfts0/crp.py` | Archive summary reproduced exactly; G2 FAIL retained |
| 13 | CQEB: E_del = P_peak τ; E_int = E_del/η_dis; E_src = E_int/η_ch; cycle = recharge + τ + cooling (sequential) | Starter + directive §2 (cqeb) | J, W, s | Virtual example values only | `sfts0/pulse.py` (preserved), `sfts0/cqeb.py` | Starter test_pulse_budget; bank balance residual 0 |
| 14 | Field-matter: F = -∇U; U = ½k_int(r-r0)² + ½k_conv(r-r0)² + ½k_sup x_r² + U_hyp; U_hyp = -E_int·a·cos(k_w(r-r0) - Ωt + φ)·exp(-(r-r0)²/2L²) | Directive §5 (this build) | J, N | E_int is a DECLARED hypothetical scale (swept, never measured); a ∈ [-1,1] from #7; E_int=0 ⇒ conventional exactly | `sfts0/field_matter.py` | Gradient FD check; energy ledger incl. ∂U/∂t channel; momentum ledger vs support impulse |
| 15 | Benettin FTLE: tangent evolution with periodic renormalization | CRP archive | 1/time | Discard 20, average over 100 time units | `sfts0/crp.py` | Short-window 0.944 vs archive 0.9288 (window-length effect, reported) |

Documented limitations carried from the sources: no physical QPU or
hardware execution exists anywhere in the references; the CRP field
model is exploratory numerics, not empirical validation (supplement's
own README); WFB constants are illustrative (revised WFB's own note).
