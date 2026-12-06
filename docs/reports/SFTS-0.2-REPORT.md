# SFTS-0.2 technical research report (SIMULATED)

## Question
Does the combined architecture (WFB + IFT + QAGLE + UST/HRM + CRP)
produce any reproducible physical advantage beyond established
field-interaction models?

## Answer from this build
No advantage is demonstrated, and several hoped-for advantages are
affirmatively not present at the tested scales:

1. The WFB diagnostic is exactly that — a diagnostic. It does not and
   must not move anything (G0 delta exactly 0). Its phase sensitivity
   is real as mathematics (E05: flipping one field's phase changes B
   by 4.2e-3 in diagnostic units) but no calibrated path from B to a
   force exists in the sources, and this build does not invent one.
2. The only force-producing hypothetical is a declared potential with
   an analyst-chosen energy scale. At E_int = 1 µJ with the coupled
   field's alignment, the payload response changes by 2.2 µm against a
   333 µm conventional response (E17) — a 0.7% effect that scales with
   the ASSUMED E_int and therefore evidences nothing physical.
3. Adaptive CRP does not beat fixed gain under matched budgets on the
   verified benchmark (archived G2 FAIL retained; revised E11 FAIL),
   and in the resonator plant the configured actuator authority is
   insufficient for its own Lyapunov certificate (violations reported).
4. Conservation is exact everywhere it is claimed: the field-matter
   engine closes energy to 1.4e-13 J and momentum to 2.7e-18 with
   independently evolved bodies (E15) — which is precisely why no
   free momentum is available to harvest: every channel is ledgered.
5. Metrology (E16): a synthetic sensor with drift, vibration, EMI and
   1% calibration error recovers the drive-scale signal with error
   ≈ the random 1σ; systematics, not noise, dominate at larger signals.
6. E18 holdout fell outside the frozen 25% tolerance (38% deviation)
   because the frozen perturbation is large against the corrected
   drive-scale metric — recorded as a fail; the protocol, not the
   data, is what needs revision next.

## What would change the answer
G3: externally supplied, calibrated measurement records showing a
reproducible residual beyond the conventional null, surviving blinded
independent replication. Nothing in simulation can substitute.

## Status of gates
G0 PASS · G1 conventional recovery demonstrated (controllers NOT
qualified) · G2 FAIL (both protocols) · G3 DISABLED (no physical
evidence) · G4/G5 DISABLED.
