"""SFTS-0.2 CLI (the preserved starter CLI `python -m sfts0` is
unchanged; these are the added commands):
    python -m sfts0.cli gates    --out results/gates
    python -m sfts0.cli campaign --out results/campaign
    python -m sfts0.cli coupled  --genus 1
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="sfts0.cli")
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("gates")
    g.add_argument("--out", type=Path, default=Path("results/gates"))
    c = sub.add_parser("campaign")
    c.add_argument("--out", type=Path, default=Path("results/campaign"))
    e = sub.add_parser("e18v03")
    e.add_argument("--out", type=Path, default=Path("results/campaign"))
    k = sub.add_parser("coupled")
    k.add_argument("--genus", type=int, default=1)
    args = ap.parse_args(argv)

    if args.cmd == "gates":
        from .experiments import g0_checks, g1_comparisons, g2_crp_comparison
        args.out.mkdir(parents=True, exist_ok=True)
        (args.out / "g0.json").write_text(json.dumps(g0_checks(), indent=2))
        (args.out / "g1.json").write_text(json.dumps(g1_comparisons(), indent=2))
        (args.out / "g2.json").write_text(json.dumps(g2_crp_comparison(), indent=2))
        print(f"gates written to {args.out}")
    elif args.cmd == "campaign":
        from .campaign import run_campaign
        args.out.mkdir(parents=True, exist_ok=True)
        result = run_campaign()
        (args.out / "campaign.json").write_text(json.dumps(result, indent=2))
        print(f"campaign written to {args.out} "
              f"(frozen hash {result['frozen_hash'][:12]}...)")
    elif args.cmd == "e18v03":
        from .campaign import run_e18_v03
        args.out.mkdir(parents=True, exist_ok=True)
        result = run_e18_v03()
        (args.out / "e18_v03.json").write_text(json.dumps(result, indent=2))
        print(f"E18 v0.3 written to {args.out} "
              f"(deviation {result['relative_deviation']:.3f} vs tolerance "
              f"{result['tolerance']}, within: {result['within_tolerance']})")
    elif args.cmd == "coupled":
        from .coupled_field import CoupledField
        from .ust_hrm import build_surface
        out = CoupledField(build_surface(args.genus)).run()
        print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
