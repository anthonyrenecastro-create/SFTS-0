"""SFTS-0 baseline runner:  python -m sfts0 --out results/new_run

Runs the six preserved baseline cases and writes a versioned JSON
report + a short markdown summary. Labels: every value is SIMULATED.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy
import scipy

from . import __version__
from .model import BASELINE_CASES, baseline_case


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="sfts0")
    ap.add_argument("--out", type=Path, default=Path("results/new_run"))
    ap.add_argument("--seed", type=int, default=1234)
    args = ap.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    cases = {}
    for name in BASELINE_CASES:
        r = baseline_case(name)
        cases[name] = {
            "observable": r["observable"],
            "momentum_drift": float(abs(r["momentum"] - r["momentum"][0]).max()),
            "com_excursion_m": float(abs(r["com"]).max()),
            "finite": bool(numpy.isfinite(r["y"]).all()),
        }
    report = {
        "label": "SIMULATED — SFTS-0 baseline (conventional plant only)",
        "sfts0_version": __version__,
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "seed": args.seed,
        "cases": cases,
    }
    blob = json.dumps(report, indent=2)
    (args.out / "baseline_report.json").write_text(blob)
    digest = hashlib.sha256(blob.encode()).hexdigest()
    lines = ["# SFTS-0 baseline run (SIMULATED)", "",
             f"Report SHA-256: `{digest}`", "",
             "| Case | Observable | Momentum drift | CoM excursion (m) |",
             "| --- | ---: | ---: | ---: |"]
    for name, c in cases.items():
        lines.append(f"| {name} | {c['observable']:.6g} | "
                     f"{c['momentum_drift']:.3g} | {c['com_excursion_m']:.3g} |")
    (args.out / "baseline_summary.md").write_text("\n".join(lines) + "\n")
    print(f"baseline run written to {args.out} (sha256 {digest[:16]}...)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
