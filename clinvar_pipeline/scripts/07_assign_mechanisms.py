#!/usr/bin/env python3
"""Assign NT signal mechanisms (uses vendor/nt_mechanism_assignment.py).

    python scripts/07_assign_mechanisms.py                 # rule set v1 (as published)
    python scripts/07_assign_mechanisms.py --ruleset v2    # revised rules -> *_v2.csv

Each rule set writes its own files, so v2 never overwrites the published tables.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

PIPELINE_ROOT = Path(__file__).resolve().parents[1]
VENDOR_ROOT = PIPELINE_ROOT / "vendor"
sys.path.insert(0, str(PIPELINE_ROOT))
sys.path.insert(0, str(VENDOR_ROOT))

from config import PATHS
from nt_mechanism_assignment import run_assignment
from export_rule_table import write_rule_table


def mechanism_paths(ruleset: str) -> tuple[str, str]:
    """(snp_csv, indel_csv) for a rule set."""
    suffix = "" if ruleset == "v1" else f"_{ruleset}"
    return PATHS[f"snp_mechanisms_csv{suffix}"], PATHS[f"indel_mechanisms_csv{suffix}"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ruleset", choices=["v1", "v2"], default="v1")
    args = parser.parse_args()

    snp_csv, indel_csv = mechanism_paths(args.ruleset)
    Path(snp_csv).parent.mkdir(parents=True, exist_ok=True)
    run_assignment(PATHS["snp_annotated_signaled"], snp_csv, "snp", ruleset=args.ruleset)
    run_assignment(PATHS["indel_annotated_signaled"], indel_csv, "indel", ruleset=args.ruleset)
    write_rule_table(ruleset=args.ruleset)
    print(f"\n✓ Mechanism assignment complete (ruleset {args.ruleset}).")


if __name__ == "__main__":
    main()
