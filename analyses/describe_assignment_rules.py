"""
describe_assignment_rules.py
=============================
Programmatically describes the EXACT rules used by NT mechanism assignment.

The rules are imported from nt_mechanism_assignment.py (the single source of
truth); this file holds no copy of them.

    python describe_assignment_rules.py                    # v2 (default), both variant types
    python describe_assignment_rules.py --ruleset v1       # rules as published in the MAGI paper
    python describe_assignment_rules.py --csv rules.csv    # machine-readable condition table

Run standalone or import describe_all_rules() / describe_mechanism() / conditions_table().
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nt_mechanism_assignment import (  # noqa: E402
    RULESET_DEFAULT,
    RULESETS,
    feature_scale,
    get_hypothesis_logic,
)

TIER_LABELS = {
    0: "TIER 0 — DEFINITIVE LOSS-OF-FUNCTION",
    1: "TIER 1 — SPLICE, EXON & CODING MECHANISMS",
    2: "TIER 2 — REGULATORY, EXPRESSION & UTR",
    3: "TIER 3 — COMPLEX / RECIPROCAL",
    4: "TIER 4 — CATCH-ALL (change beyond the element's noise floor)",
    5: "TIER 5 — SEQUENCE-MODEL / CONTEXT FALLBACK",
}

_OPERATOR = {"negative": "≤", "positive": "≥", "any": "|abs| ≥"}


def _ref_feature(feature):
    return "REF_" + feature[2:] if feature.startswith("D_") else None


def _format_condition(cond: dict) -> str:
    feat = cond["feature"].replace("D_BED_", "")
    text = f"{feat} {_OPERATOR[cond['direction']]} {cond['threshold']}"
    if "ref_min" in cond:
        ref = cond.get("ref_feature") or _ref_feature(cond["feature"])
        text += f" [and {ref} ≥ {cond['ref_min']}]"
    return text


def describe_mechanism(name: str, rules: dict) -> str:
    lines = [
        f"MECHANISM: {name}",
        f"  Priority tier: {rules['priority']}",
        f"  Source: {rules.get('source', 'model')}",
        f"  Description: {rules['description']}",
    ]
    primary = rules["primary"]
    if len(primary) == 1:
        lines.append(f"  Rule: {_format_condition(primary[0])}")
    else:
        lines.append(f"  Rule (ANY of): {' OR '.join(_format_condition(c) for c in primary)}")
    secondary = rules.get("secondary", [])
    if secondary:
        lines.append(f"  AND also requires (ALL of): {' AND '.join(_format_condition(c) for c in secondary)}")
    return "\n".join(lines)


def _features(logic):
    feats = []
    for rules in logic.values():
        for cond in rules["primary"] + rules.get("secondary", []):
            for f in (cond["feature"], cond.get("ref_feature") or (_ref_feature(cond["feature"]) if "ref_min" in cond else None)):
                if f and f not in feats:
                    feats.append(f)
    return feats


def describe_all_rules(variant_type="snp", ruleset=RULESET_DEFAULT) -> str:
    vt = variant_type.strip().lower()
    logic = get_hypothesis_logic(vt, ruleset)
    s = []
    s.append("=" * 72)
    s.append(f"NT MECHANISM ASSIGNMENT RULES — {vt.upper()} — ruleset {ruleset} — COMPLETE SPECIFICATION")
    s.append("=" * 72)
    s.append("")
    s.append("ASSIGNMENT ALGORITHM:")
    s.append("  1. Mechanisms are evaluated in priority order (0 = highest); rule order breaks ties.")
    s.append("  2. Within each mechanism:")
    s.append("     a. PRIMARY conditions use OR logic: at least one must pass.")
    s.append("     b. SECONDARY conditions use AND logic: all must pass (if any exist).")
    s.append("     c. A condition with [and REF_... ≥ x] also needs the element present at REF.")
    s.append("  3. A variant can match MULTIPLE mechanisms.")
    s.append("     - NT_Mechanism = the first (highest priority) match.")
    s.append("     - NT_All_Mechanisms = all matches, listed with their priority.")
    s.append("  4. If no mechanism matches, the variant is UNCERTAIN_SIGNIFICANCE.")
    s.append("  5. NaN / missing feature values are treated as 0 (a 'negative' test then passes).")
    s.append("  6. Rules with Source 'annotation' use allele lengths / transcript models, not NTv3;")
    s.append("     NT_Model_Mechanism repeats step 3 over model-derived rules only.")
    s.append("")
    s.append("DIRECTION SEMANTICS:")
    s.append("  'negative'  → value ≤ threshold  (signal LOSS)")
    s.append("  'positive'  → value ≥ threshold  (signal GAIN)")
    s.append("  'any'       → |value| ≥ |threshold|  (any change)")
    s.append("")
    s.append("FEATURE SCALES (sigmoid or not):")
    for f in _features(logic):
        s.append(f"  {f:<32} {feature_scale(f)}")
    s.append("")

    by_tier = {}
    for name, rules in logic.items():
        by_tier.setdefault(rules["priority"], []).append((name, rules))
    for tier in sorted(by_tier):
        s.append("-" * 72)
        s.append(TIER_LABELS.get(tier, f"TIER {tier}"))
        s.append("-" * 72)
        for name, rules in by_tier[tier]:
            s.append("")
            s.append(describe_mechanism(name, rules))
        s.append("")

    s.append("=" * 72)
    s.append("SUMMARY TABLE")
    s.append("=" * 72)
    s.append(f"{'Mechanism':<42} {'Tier':>4}  {'#Primary':>8}  {'#Secondary':>10}  Primary Features")
    s.append("-" * 120)
    for tier in sorted(by_tier):
        for name, rules in by_tier[tier]:
            feats = ", ".join(dict.fromkeys(c["feature"].replace("D_BED_", "") for c in rules["primary"]))
            s.append(f"{name:<42} {tier:>4}  {len(rules['primary']):>8}  {len(rules.get('secondary', [])):>10}  {feats}")
    s.append(f"\nTotal mechanisms defined: {len(logic)}")
    return "\n".join(s)


def describe_feature_usage(variant_type="snp", ruleset=RULESET_DEFAULT) -> str:
    logic = get_hypothesis_logic(variant_type, ruleset)
    feature_to_mechs = {}
    for name, rules in logic.items():
        for cond in rules["primary"] + rules.get("secondary", []):
            feature_to_mechs.setdefault(cond["feature"], []).append(name)
    lines = [f"FEATURE USAGE MAP — {variant_type.upper()} — ruleset {ruleset}", "=" * 60]
    for feat in sorted(feature_to_mechs):
        mechs = feature_to_mechs[feat]
        lines.append(f"  {feat.replace('D_BED_', ''):<35} → {len(mechs)} mechanisms: {', '.join(mechs)}")
    lines.append(f"\nTotal unique features referenced: {len(feature_to_mechs)}")
    return "\n".join(lines)


def conditions_table(ruleset=RULESET_DEFAULT) -> pd.DataFrame:
    """One row per condition, both variant types: the machine-readable companion to Table S1."""
    rows = []
    for vt in ("snp", "indel"):
        for order, (name, rules) in enumerate(get_hypothesis_logic(vt, ruleset).items()):
            for role in ("primary", "secondary"):
                for cond in rules.get(role, []):
                    rows.append({
                        "ruleset": ruleset,
                        "variant_type": vt,
                        "mechanism": name,
                        "priority": rules["priority"],
                        "rule_order": order,
                        "role": role,
                        "feature": cond["feature"],
                        "direction": cond["direction"],
                        "threshold": cond["threshold"],
                        "ref_min": cond.get("ref_min"),
                        "source": rules.get("source", "model"),
                        "feature_scale": feature_scale(cond["feature"]),
                        "description": rules["description"],
                    })
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ruleset", default=RULESET_DEFAULT, choices=RULESETS)
    ap.add_argument("--csv", help="write the machine-readable condition table here")
    args = ap.parse_args()
    if args.csv:
        conditions_table(args.ruleset).to_csv(args.csv, index=False)
        print(f"wrote {args.csv}")
        return
    for vt in ("snp", "indel"):
        print(describe_all_rules(vt, args.ruleset))
        print("\n")
        print(describe_feature_usage(vt, args.ruleset))
        print("\n\n")


if __name__ == "__main__":
    main()
