"""
make_table_s1.py
================
Regenerate Supplementary Table S1 (mechanism rules) from nt_mechanism_assignment.py.

    cd clinvar_pipeline && .venv/bin/python ../analyses/make_table_s1.py [--ruleset v2]

Writes to analyses/generated_tables/:
  table_s1_rules_<rs>.csv         one row per mechanism: tier, order, rule text, threshold basis
  table_s1_conditions_<rs>.csv    machine-readable companion: one row per condition
  table_s1_validation_<rs>.csv    per-mechanism primary assignments on the ClinVar sets
  table_s1_<rs>.xlsx              all of the above plus v1 for comparison (needs openpyxl)
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import nt_mechanism_assignment as nma  # noqa: E402
from describe_assignment_rules import _format_condition, conditions_table  # noqa: E402

PIPE = HERE.parent / "clinvar_pipeline"
sys.path.insert(0, str(PIPE))
from config import PATHS  # noqa: E402  (pipeline data locations)
OUT = HERE / "generated_tables"

V1 = "Unchanged from v1 (set by the authors, not re-tuned); checked post hoc on ClinVar"
FLOOR = "Benign-SNV 99th percentile of |delta| per element, rounded up, floor 0.08 (n=18,724)"
BASIS = {
    "SPLICE_SITE_DESTROYED": V1 + "; description no longer says canonical (34% of acceptor calls have REF < 0.5)",
    "START_LOSS": V1,
    "STOP_CODON_DISRUPTION": V1,
    "SPLICE_SITE_WEAKENED": "Upper bound -0.08 = splice_donor noise floor (benign p99 0.068; acceptor 0.049); "
                            "REF >= 0.5 chosen over 0.3 (fracP 0.93 vs 0.85); lower bound = SPLICE_SITE_DESTROYED",
    "CRYPTIC_SPLICE_GAIN": V1,
    "SPLICE_INDUCED_EXONIZATION": V1 + "; requires a splice-site change at the variant (any |delta| >= 0.08): "
                                  "without one SNV calls sat at background (25 SNVs, 48% pathogenic)",
    "SPLICE_INDUCED_INTRONIZATION": V1 + " (v1 SPLICE_INDUCED_INTRON_RETENTION, renamed: intron gain with "
                                    "exon loss is the exon end read as intron; rationales say skipping 35%, "
                                    "retention 1.5%); acceptor loss added (16 SNVs, 94% pathogenic)",
    "EXON_SKIPPING_INDUCED": V1,
    "CONSTITUTIVE_EXON_LOSS": V1,
    "EXON_LOSS": "v1 EXON_LOSS (-0.2) merged with v1 CODING_LOSS (-0.15); the merged rule takes CODING_LOSS's threshold",
    "ORF_DISRUPTION": V1,
    "CRYPTIC_EXON_INCLUSION": V1,
    "START_CODON_WEAKENED": "-0.12 = start_codon noise floor (benign p99 0.120); REF >= 0.3; replaces v1 "
                            "START_LOSS_WITH_* (which used -0.1 plus a corroborating element)",
    "PROMOTER_DESTRUCTION": V1 + "; non-coding guard REF_BED_ORF <= 0.5 added; not when DNase rises >= 1.1 "
                            "(DNase gave the MPRA direction in all 3 conflicts)",
    "ENHANCER_DESTRUCTION": V1 + "; non-coding guard REF_BED_ORF <= 0.5 added; not when DNase rises >= 1.1 "
                            "(DNase gave the MPRA direction in all 3 conflicts)",
    "REGULATORY_GAIN": V1 + "; non-coding guard REF_BED_ORF <= 0.5 added; not when DNase falls <= -1.1",
    "UTR5_DISRUPTION": V1 + "; non-coding guard REF_BED_ORF <= 0.5 added; loss on either strand "
                         "(v1 counted a minus-strand gain; +/- are the gene strand)",
    "UTR3_DISRUPTION": V1 + "; non-coding guard REF_BED_ORF <= 0.5 added; loss on either strand "
                         "(v1 counted a minus-strand gain; +/- are the gene strand)",
    "POLYA_SIGNAL_LOSS": V1 + "; non-coding guard REF_BED_ORF <= 0.5 added",
    "CTCF_BOUNDARY_DISRUPTION": V1 + "; non-coding guard REF_BED_ORF <= 0.5 added",
    "ACCESSIBILITY_LOSS": "Benign-SNV 99th percentile of |LFC_max_abs_DNase| (1.08 -> 1.1); non-coding only; "
                          "direction checked on the MPRA validation set (84% of 359 variants vs 69% majority baseline)",
    "ACCESSIBILITY_GAIN": "As ACCESSIBILITY_LOSS, for gains",
    "CRYPTIC_ORF_GAIN": V1 + "; non-coding guard added (16-19% of calls were already inside the ORF)",
    "ABERRANT_EXON_INCLUSION": V1,
    "SPLICE_CHANGE": FLOOR,
    "EXON_CHANGE": FLOOR,
    "INTRON_CHANGE": FLOOR,
    "CODON_CHANGE": FLOOR,
    "REGULATORY_ELEMENT_LOSS": FLOOR + "; non-coding guard REF_BED_ORF <= 0.5; direction = sign of the largest "
                               "regulatory-element delta (element direction; not validated as expression direction)",
    "REGULATORY_ELEMENT_GAIN": "As REGULATORY_ELEMENT_LOSS, for gains",
    "UTR_CHANGE": FLOOR + "; non-coding guard REF_BED_ORF <= 0.5",
    "EXONIC_REGULATORY_ELEMENT_LOSS": FLOOR + "; inside the predicted ORF (REF_BED_ORF >= 0.5); after the splice/exon/codon "
                                      "catch-alls; direction as REGULATORY_ELEMENT_LOSS",
    "EXONIC_REGULATORY_ELEMENT_GAIN": "As EXONIC_REGULATORY_ELEMENT_LOSS, for gains",
    "GENE_CHANGE": FLOOR,
    "FRAMESHIFT_NMD": "Exact: length change mod 3; NMD by the 50-nt rule on MANE Select (ptc_distance_vs_signal.py)",
    "FRAMESHIFT_NMD_ESCAPE": "Exact: length change mod 3; NMD escape by the 50-nt rule on MANE Select",
    "FRAMESHIFT": "Exact: length change mod 3; ORF context REF_BED_ORF >= 0.5 (probability midpoint; "
                  "agrees with MANE CDS for 96% of indels); for indels not in the PTC table",
    "INFRAME_INDEL": "Exact: length change mod 3 = 0; ORF context REF_BED_ORF >= 0.5",
    "SEQUENCE_MODEL_DISRUPTED": "v1 thresholds (KL_max 2.0, EMB_cosine_dist 0.15) unchanged; v1's "
                                "MLM_logprob_delta condition dropped (AUROC 0.53 vs 0.64-0.67)",
}

FAMILY = {"splice": ["SPLICE_SITE_DESTROYED", "SPLICE_SITE_WEAKENED", "CRYPTIC_SPLICE_GAIN",
                     "SPLICE_INDUCED_EXONIZATION", "SPLICE_INDUCED_INTRONIZATION", "EXON_SKIPPING_INDUCED",
                     "CONSTITUTIVE_EXON_LOSS", "EXON_LOSS", "CRYPTIC_EXON_INCLUSION", "ABERRANT_EXON_INCLUSION",
                     "SPLICE_CHANGE", "EXON_CHANGE", "INTRON_CHANGE"],
          "start": ["START_LOSS", "START_CODON_WEAKENED"],
          "frameshift": ["FRAMESHIFT", "FRAMESHIFT_NMD", "FRAMESHIFT_NMD_ESCAPE"],
          "inframe": ["INFRAME_INDEL"]}
FAMILY_OF = {m: f for f, ms in FAMILY.items() for m in ms}
_NEG = re.compile(r"\b(not|no|unlikely|without|does not|did not|unclear|uncertain|unknown|has not been)\b", re.I)
_TAG = {"splice": re.compile(r"splic|donor|acceptor|exon skipping|intron retention|cryptic", re.I),
        "start": re.compile(r"initiator methionine|start codon|translation(al)? initiation|p\.Met1\b|p\.M1[A-Z?]", re.I),
        "frameshift": re.compile(r"frameshift|fs\*|fsTer|frame shift", re.I),
        "inframe": re.compile(r"in[- ]frame", re.I)}


def _names_family(text, fam):
    if not isinstance(text, str):
        return False
    if fam != "splice":
        return bool(_TAG[fam].search(text))
    return any(_TAG[fam].search(s) and not _NEG.search(s) for s in re.split(r"(?<=[.;|])\s+", text))


def rules_table(ruleset):
    rows = []
    snp, ind = nma.get_hypothesis_logic("snp", ruleset), nma.get_hypothesis_logic("indel", ruleset)
    order = list(dict.fromkeys(list(snp) + list(ind)))
    order.sort(key=lambda m: (snp.get(m, ind.get(m))["priority"]))  # stable: keeps rule order in tier
    for i, m in enumerate(order, 1):
        r = snp.get(m, ind.get(m))
        applies = "SNV + indel" if (m in snp and m in ind) else ("SNV" if m in snp else "indel")
        rule = " OR ".join(_format_condition(c) for c in r["primary"])
        if r.get("secondary"):
            rule = f"({rule}) AND " + " AND ".join(_format_condition(c) for c in r["secondary"])
        rows.append({"Order": i, "Tier": r["priority"], "Mechanism": m, "Applies to": applies,
                     "Source": r.get("source", "model"), "Rule": rule, "Description": r["description"],
                     "Threshold basis": BASIS.get(m, V1) if ruleset == "v2" else ""})
    return pd.DataFrame(rows)


def _track_ids():
    """DNase and GTEx RNA-seq track ids: the BigWig inputs of v2 (accessibility rules, RNA tags)."""
    meta = pd.read_csv(PATHS["tracks_metadata"])
    keep = meta.assay.astype(str).str.contains("DNase") | ((meta.assay == "RNA-seq") & (meta.dataset == "gtex"))
    return set(meta.loc[keep, "file_id"].astype(str))


def _load(path):
    names = pq.ParquetFile(path).schema_arrow.names
    ids = _track_ids()
    cols = [c for c in names if not c.startswith(("D_BW_", "REF_BW_")) or c.split("_BW_", 1)[1] in ids]
    df = pd.read_parquet(path, columns=cols)
    df["y"] = df["label"].astype(int)
    return df


def validation_table(ruleset, ptc):
    out = []
    sets = [("snp", PATHS["snp_deltas"], PATHS["snp_annotated_signaled"]),
            ("indel", PATHS["indel_deltas"], PATHS["indel_annotated_signaled"])]
    for vt, full_p, coh_p in sets:
        logic = nma.get_hypothesis_logic(vt, ruleset)
        full, coh = _load(full_p), _load(coh_p)
        for d in (full, coh):
            if ruleset != "v1":
                nma.add_derived_features(d, vt, track_metadata=PATHS["tracks_metadata"],
                                         ptc_table=ptc if vt == "indel" else None)
        full = nma.assign_mechanisms_vectorized(full, logic)
        coh = nma.assign_mechanisms_vectorized(coh, logic)
        P, B = full.y.sum(), (1 - full.y).sum()
        for m in list(logic) + ["UNCERTAIN_SIGNIFICANCE"]:
            g = full[full.NT_Mechanism == m]
            h = coh[coh.NT_Mechanism == m]
            p = int(g.y.sum())
            fam = FAMILY_OF.get(m)
            out.append({"Variant type": "SNV" if vt == "snp" else "indel", "Mechanism": m,
                        "n (primary, labelled set)": len(g),
                        "Fraction pathogenic": round(g.y.mean(), 3) if len(g) else np.nan,
                        "Background fraction pathogenic": round(full.y.mean(), 3),
                        "log2 odds ratio": (round(np.log2(((p + .5) * (B - (len(g) - p) + .5)) /
                                                          (((len(g) - p) + .5) * (P - p + .5))), 2)
                                            if len(g) else np.nan),
                        "n (primary, rationale cohort)": len(h),
                        "Rationale names this family": (round(h.FullRationale.map(lambda t: _names_family(t, fam)).mean(), 3)
                                                        if fam and len(h) else np.nan),
                        "Family": fam or ""})
    return pd.DataFrame(out)


def write_xlsx(path, sheets, notes):
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
    wb = Workbook()
    wb.remove(wb.active)
    head = Font(name="Arial", bold=True, color="FFFFFF")
    fill = PatternFill("solid", fgColor="1F4E79")
    body = Font(name="Arial", size=10)
    widths = {"Rule": 70, "Description": 55, "Threshold basis": 60, "feature_scale": 60, "description": 55,
              "Mechanism": 34, "mechanism": 34, "feature": 32, "Text": 120}
    for name, df in sheets.items():
        ws = wb.create_sheet(name)
        ws.append(list(df.columns))
        for row in df.itertuples(index=False):
            ws.append([None if (isinstance(v, float) and np.isnan(v)) else v for v in row])
        for c in ws[1]:
            c.font, c.fill = head, fill
            c.alignment = Alignment(wrap_text=True, vertical="center")
        for row in ws.iter_rows(min_row=2):
            for c in row:
                c.font = body
                c.alignment = Alignment(wrap_text=True, vertical="top")
        for j, col in enumerate(df.columns, 1):
            ws.column_dimensions[get_column_letter(j)].width = widths.get(col, max(10, min(22, len(str(col)) + 2)))
        ws.freeze_panes = "A2"
        if name in notes:
            r = ws.max_row + 2
            ws.cell(r, 1, notes[name]).font = Font(name="Arial", italic=True, size=9)
    wb.save(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ruleset", default=nma.RULESET_DEFAULT, choices=nma.RULESETS)
    ap.add_argument("--no-validation", action="store_true", help="skip the ClinVar validation table")
    args = ap.parse_args()
    rs = args.ruleset
    OUT.mkdir(exist_ok=True)
    rules, conds = rules_table(rs), conditions_table(rs)
    rules.to_csv(OUT / f"table_s1_rules_{rs}.csv", index=False)
    conds.to_csv(OUT / f"table_s1_conditions_{rs}.csv", index=False)
    sheets = {"S1 rules": rules, "S1 conditions": conds}
    if not args.no_validation:
        ptc = nma.default_ptc_table()
        val = validation_table(rs, ptc)
        val.to_csv(OUT / f"table_s1_validation_{rs}.csv", index=False)
        sheets["Validation"] = val
    if rs != "v1":
        sheets["v1 rules (published)"] = rules_table("v1")
        sheets["Feature scales"] = pd.DataFrame([{"Feature (prefix)": k, "Scale": v} for k, v in nma.FEATURE_SCALES.items()])
    notes = {
        "S1 rules": "Assignment: rules are tested in Order; the first match is NT_Mechanism. Primary conditions are "
                    "OR-ed, secondary AND-ed; [and REF_x >= t] is a presence guard. Missing values count as 0. "
                    "Source 'annotation' = from allele lengths / MANE transcripts, not NTv3 "
                    "(NT_Model_Mechanism gives the model-only call). Generated by analyses/make_table_s1.py.",
        "Validation": "Labelled sets: 40,976 ClinVar SNVs and 13,064 indels (SongLab / GFM-Bench). Rationale cohort: "
                      "9,786 SNVs / 12,301 indels with ClinVar submission text; 'Rationale names this family' is a "
                      "regex match on that text (splice sentences with negations excluded).",
    }
    try:
        write_xlsx(OUT / f"table_s1_{rs}.xlsx", sheets, notes)
        print(f"wrote {OUT / f'table_s1_{rs}.xlsx'}")
    except ImportError:
        print("openpyxl not installed: wrote CSVs only")
    print(f"wrote CSVs to {OUT}: {len(rules)} mechanisms, {len(conds)} conditions")


if __name__ == "__main__":
    main()
