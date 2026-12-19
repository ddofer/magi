"""Supp Table S1: full deterministic rule table exported from the engine (not re-declared)."""
from common import *
from nt_mechanism_assignment import get_hypothesis_logic  # analyses/nt_mechanism_assignment.py

OP = {"negative": "<=", "positive": ">=", "any": "|x| >="}
rows_long, rows_wide = [], []
logics = {"SNV": get_hypothesis_logic("snp"), "indel": get_hypothesis_logic("indel")}
seen = {}
for vt, logic in logics.items():
    for name, r in sorted(logic.items(), key=lambda kv: kv[1]["priority"]):
        key = (name, json.dumps(r, sort_keys=True))
        seen.setdefault(key, []).append(vt)
        for role in ("primary", "secondary"):
            for c in r[role]:
                rows_long.append(dict(variant_type=vt, mechanism=name, tier=r["priority"], condition_role=role,
                                      feature=c["feature"], operator=OP[c["direction"]], threshold=c["threshold"],
                                      description=r["description"]))
for (name, js), vts in seen.items():
    r = json.loads(js)
    fmt = lambda c: f"{c['feature']} {OP[c['direction']]} {abs(c['threshold']) if c['direction']=='any' else c['threshold']}"
    rows_wide.append(dict(mechanism=name, tier=r["priority"], applies_to="both" if len(vts) == 2 else vts[0],
                          primary_conditions_OR=" OR ".join(fmt(c) for c in r["primary"]),
                          secondary_conditions_AND=" AND ".join(fmt(c) for c in r["secondary"]) or "(none)",
                          description=r["description"]))
wide = pd.DataFrame(rows_wide).sort_values(["tier", "applies_to", "mechanism"])
wide.to_csv(ROOT / "revision/supp/supp_S1_rule_table.csv", index=False)
pd.DataFrame(rows_long).to_csv(ROOT / "revision/supp/supp_S1_rule_table_long.csv", index=False)
print(wide.to_string(index=False))
print("\nmechanisms per variant type:", {vt: len(l) for vt, l in logics.items()})
print("tier counts:", wide.groupby("tier").size().to_dict())
