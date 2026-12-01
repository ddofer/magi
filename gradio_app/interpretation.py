#!/usr/bin/env python3
"""
Rule-based signal interpretation for the MAGI Gradio app.

Applies MAGI's mechanism rules to app outputs: rule set v2 gives the call, and the
v1 rules' call (the paper's Table S1) is kept in NT_v1_* columns. The older
ranked-track summary is used by the case-study asset generator.
"""

from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

DATA_DIR = Path(__file__).resolve().parent / "data"


def _load_paper_rules():
    app_dir = Path(__file__).resolve().parent
    path = app_dir.parent / "clinvar_pipeline/vendor/nt_mechanism_assignment.py"
    if not path.is_file():
        # The Space ships the canonical files (with nt_rules_v2.py) alongside the app.
        path = app_dir / path.name
    spec = spec_from_file_location("magi_paper_rules", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_PAPER_RULES = _load_paper_rules()
# The pipeline z-scores these against its cohort before the rules use them; the app has raw values.
_COHORT_SCALED = {"MLM_logprob_ref", "MLM_logprob_alt", "MLM_logprob_delta"}
# The model's own outputs; v2's derived inputs read 0, not missing, when these are absent.
_MODEL_OUTPUTS = ("D_BED_", "REF_BED_", "MLM_", "EMB_")
_V1_COLUMNS = {"NT_Mechanism": "NT_v1_Mechanism", "NT_Trigger": "NT_v1_Trigger",
               "NT_All_Mechanisms": "NT_v1_All_Mechanisms"}


@lru_cache(maxsize=None)
def _track_metadata():
    """BigWig track metadata: v2's DNase-accessibility and GTEx expression features."""
    return pd.read_csv(DATA_DIR / "functional_tracks_metadata_human.csv", encoding="utf-8-sig")


@lru_cache(maxsize=None)
def _ptc_table():
    """Premature-stop table for ClinVar frameshifts (FRAMESHIFT_NMD / _ESCAPE); None if absent."""
    path = DATA_DIR / "frameshift_ptc.parquet"
    return pd.read_parquet(path) if path.is_file() else None


def _calls(rows, kind, ruleset, failed, same_length, human):
    """One rule set's NT_* columns for rows of one kind ("snp" or "indel")."""
    if ruleset == "v2":
        rows = rows.copy()
        # Saved results keep only their 50 largest BigWig changes, too few for the DNase and RNA features.
        saved = rows.get("result_source", pd.Series(None, index=rows.index)).eq("saved")
        if saved.any():
            rows.loc[saved, rows.columns[rows.columns.str.startswith(("D_BW_", "REF_BW_"))]] = np.nan
        rows = _PAPER_RULES.add_derived_features(
            rows, kind, track_metadata=_track_metadata(),
            # The PTC table holds human (GRCh38) ClinVar frameshifts.
            ptc_table=_ptc_table() if human and {"chrom", "pos"} <= set(rows.columns) else None,
        )
    rules = _PAPER_RULES.get_hypothesis_logic(kind, ruleset=ruleset)
    conditions = [c for rule in rules.values() for c in rule["primary"] + rule.get("secondary", [])]
    # Presence guards (ref_min) read the REF score of the same element.
    references = {c.get("ref_feature") or _PAPER_RULES._ref_feature(c["feature"]) for c in conditions if "ref_min" in c}
    features = sorted(({c["feature"] for c in conditions} | references) & set(rows.columns) - _COHORT_SCALED)
    inputs = rows[features].replace([np.inf, -np.inf], np.nan)
    inputs = inputs.where(~failed, np.nan, axis=0)
    if kind == "indel":
        # Equal-length multi-base substitutions use the shared annotation rules only.
        sequence = [name for name in features if name.startswith(("MLM_", "EMB_"))]
        inputs.loc[same_length, sequence] = np.nan
    calls = _PAPER_RULES.assign_mechanisms_vectorized(inputs, rules).filter(regex=r"^NT_")
    model = [name for name in features if name.startswith(_MODEL_OUTPUTS)]
    calls["NT_Scored"] = inputs[model].notna().any(axis=1)
    if ruleset == "v2":
        calls["NT_Context"] = _PAPER_RULES.coding_context(rows).where(~failed, "")
        calls["NT_Tags"] = _PAPER_RULES.rna_tags(rows).where(~failed, "")
    return calls


def assign_app_mechanisms(df: pd.DataFrame, human: bool = True) -> pd.DataFrame:
    """Append v2 calls (NT_*) and the v1 call (NT_v1_*) without changing the raw features."""
    rows = df.reset_index(drop=True)
    ref_len, alt_len = rows["ref"].str.len(), rows["alt"].str.len()
    snv = (ref_len == 1) & (alt_len == 1)
    failed = rows.get("fetch_error", pd.Series("", index=rows.index)).fillna("").ne("")
    same_length = ref_len == alt_len
    out = {}
    for ruleset in ("v2", "v1"):
        parts = [
            _calls(rows.loc[mask], kind, ruleset, failed[mask], same_length[mask], human)
            for kind, mask in (("snp", snv), ("indel", ~snv)) if mask.any()
        ]
        out[ruleset] = pd.concat(parts).sort_index()
    v1 = out["v1"][list(_V1_COLUMNS)].rename(columns=_V1_COLUMNS)
    calls = pd.concat([out["v2"], v1], axis=1).set_axis(df.index)
    return pd.concat([df.drop(columns=calls.columns, errors="ignore"), calls], axis=1)


_LABEL_WORDS = {"ORF": "ORF", "UTR": "UTR", "UTR5": "5\u2032 UTR", "UTR3": "3\u2032 UTR", "CTCF": "CTCF",
                "NMD": "NMD", "POLYA": "polyA", "DNA": "DNA"}


def _mechanism_label(name: str) -> str:
    return " ".join(_LABEL_WORDS.get(word, word.lower()) for word in name.split("_"))


# Triggers of the rules that read the alleles or the PTC table, in words.
_TRIGGER_TEXT = {
    "FS_frameshift": "length change not a multiple of 3",
    "FS_inframe": "length change a multiple of 3",
    "NMD_predicted": "premature stop predicted to trigger NMD",
    "NMD_escape": "premature stop predicted to escape NMD",
}


def _trigger(text: str) -> str:
    words = _TRIGGER_TEXT.get(text.split("=")[0])
    return words or f"`{text}`"


_CONTEXT = {"in_predicted_ORF": "inside the predicted ORF", "outside_predicted_ORF": "outside the predicted ORF"}


def render_app_mechanism(row: pd.Series) -> str:
    heading = "### MAGI mechanism"
    if not row["NT_Scored"]:
        return f"{heading}\n\nNo scorable rule inputs."
    if row["NT_Mechanism_Count"]:
        lines = [heading, f"**Top match** · {_mechanism_label(row['NT_Mechanism'])}", f"**Trigger** · {_trigger(row['NT_Trigger'])}"]
        matches = row["NT_All_Mechanisms"].split("; ")[1:]
        if matches:
            other_names = ", ".join(_mechanism_label(match.split("(")[0]) for match in matches[:3])
            label = "Other matches include" if len(matches) > 3 else "Other matches"
            lines.append(f"**{label}** · {other_names}")
    else:
        lines = [heading, "No rule matched."]
    context = _CONTEXT.get(row.get("NT_Context") or "")
    if context:
        lines.append(f"**Position** · {context}")
    tags = row.get("NT_Tags")
    if isinstance(tags, str) and tags:
        lines.append(f"**RNA tags** · `{tags}`")
    v1 = row.get("NT_v1_Mechanism")
    lines.append(f"*Rules v2. v1 rules: {_mechanism_label(v1)}.*" if isinstance(v1, str) and v1 else "*Rules v2.*")
    return "\n\n".join(lines)


STRONG_DELTA = 0.20
MODERATE_DELTA = 0.10
WEAK_DELTA = 0.05

LLR_STRONG_NEG = -3.0
LLR_MODERATE_NEG = -1.5
LLR_POSITIVE = 1.0

KL_STRONG = 0.30
KL_MODERATE = 0.15

BED_FEATURE_LABELS: Dict[str, Tuple[str, str]] = {
    "mRNA_splice": ("splice-site recognition", "splice disruption"),
    "coding_sequence": ("coding sequence identity", "coding disruption"),
    "mRNA_exon": ("exonic structure", "coding or exon-level disruption"),
    "start_codon": ("translation initiation", "start-codon disruption"),
    "stop_codon": ("translation termination", "stop-codon disruption"),
    "mRNA_promoter": ("promoter activity", "promoter-regulatory disruption"),
    "five_prime_UTR": ("5' UTR regulation", "UTR-level regulation change"),
    "three_prime_UTR": ("3' UTR regulation", "UTR-level regulation change"),
    "mRNA_intron": ("intronic transcript context", "intronic transcript disruption"),
    "gene": ("genic context", "genic structural disruption"),
    "other": ("annotated genomic context", "localized genomic disruption"),
}


def _is_missing(value) -> bool:
    return value is None or (isinstance(value, float) and np.isnan(value))


def _fmt_value(value, fmt: str = ".3f", na: str = "N/A") -> str:
    if value is None:
        return na
    try:
        if pd.isna(value):
            return na
    except TypeError:
        pass
    try:
        return format(float(value), fmt)
    except (TypeError, ValueError):
        return na


def _strength_from_delta(delta: float) -> str:
    magnitude = abs(delta)
    if magnitude >= STRONG_DELTA:
        return "strong"
    if magnitude >= MODERATE_DELTA:
        return "moderate"
    if magnitude >= WEAK_DELTA:
        return "subtle"
    return "weak"


def _direction_word(delta: float) -> str:
    return "gain" if delta > 0 else "loss"


def _top_ranked_by_type(ranked: List[Dict], track_type: str, k: int = 2) -> List[Dict]:
    return [item for item in ranked if item.get("track_type") == track_type][:k]


def _humanize_bw_context(display_name: str) -> str:
    parts = [part.strip() for part in str(display_name).split("|") if part.strip()]
    if not parts:
        return str(display_name)
    if len(parts) == 1:
        return parts[0]
    if len(parts) == 2:
        return f"{parts[0]} ({parts[1]})"
    return f"{parts[0]} ({parts[1]}, {parts[2]})"


def _bed_mechanism(track_id: str) -> Tuple[str, str]:
    return BED_FEATURE_LABELS.get(
        track_id,
        (track_id.replace("_", " "), "localized structural disruption"),
    )


def _primary_mechanism(
    ranked: List[Dict], row: pd.Series, variant_type: str
) -> Tuple[str, str]:
    bed_ranked = _top_ranked_by_type(ranked, "BED", k=5)
    for item in bed_ranked:
        if abs(float(item.get("delta", 0.0))) < WEAK_DELTA:
            continue
        label, mechanism = _bed_mechanism(str(item.get("track_id", "other")))
        return mechanism, f"The strongest BED signal points to {label}."

    bw_ranked = _top_ranked_by_type(ranked, "BigWig", k=3)
    if bw_ranked and abs(float(bw_ranked[0].get("delta", 0.0))) >= MODERATE_DELTA:
        context = _humanize_bw_context(str(bw_ranked[0].get("display_name", "track")))
        return (
            "context-specific regulatory change",
            f"The strongest ranked context signal suggests a shift in {context}.",
        )

    llr = row.get("LLR", np.nan)
    kl_mean = row.get("MLM_KL_mean", np.nan)
    if not _is_missing(llr) and float(llr) <= LLR_MODERATE_NEG:
        return (
            "sequence-constraint signal",
            "The sequence model ranks the alternate sequence as less likely even without a dominant BED or BigWig signal.",
        )
    if not _is_missing(kl_mean) and float(kl_mean) >= KL_MODERATE:
        return (
            "sequence-disruption signal",
            "Token-level sequence distributions shift even though no single BED or BigWig track dominates.",
        )

    return (
        "mixed or weak evidence",
        f"No single {variant_type.lower()} mechanism dominates the current rule-based evidence.",
    )


def _bed_evidence_lines(ranked: List[Dict]) -> List[str]:
    lines: List[str] = []
    for item in _top_ranked_by_type(ranked, "BED", k=2):
        delta = float(item.get("delta", 0.0))
        label, _ = _bed_mechanism(str(item.get("track_id", "other")))
        strength = _strength_from_delta(delta)
        direction = _direction_word(delta)
        ref_val = _fmt_value(item.get("ref_val"))
        alt_val = _fmt_value(item.get("alt_val"))
        lines.append(
            f"BED `{item['track_id']}` shows a {strength} {direction} in {label} "
            f"(REF {ref_val} → ALT {alt_val}, Δ={delta:+.3f})."
        )
    return lines


def _bw_evidence_lines(ranked: List[Dict]) -> List[str]:
    lines: List[str] = []
    for item in _top_ranked_by_type(ranked, "BigWig", k=2):
        delta = float(item.get("delta", 0.0))
        strength = _strength_from_delta(delta)
        direction = _direction_word(delta)
        ref_val = _fmt_value(item.get("ref_val"))
        alt_val = _fmt_value(item.get("alt_val"))
        context = _humanize_bw_context(
            str(item.get("display_name", item.get("track_id", "track")))
        )
        lines.append(
            f"Context track `{context}` has a {strength} {direction} "
            f"(REF {ref_val} → ALT {alt_val}, Δ={delta:+.3f})."
        )
    return lines


def _sequence_evidence_lines(row: pd.Series, variant_type: str) -> List[str]:
    lines: List[str] = []

    llr = row.get("LLR", np.nan)
    if not _is_missing(llr):
        llr = float(llr)
        if llr <= LLR_STRONG_NEG:
            lines.append(
                f"Sequence-model evidence is strong: LLR {llr:.3f} makes the alternate sequence much less plausible than reference."
            )
        elif llr <= LLR_MODERATE_NEG:
            lines.append(
                f"Sequence-model evidence is supportive: LLR {llr:.3f} penalizes the alternate sequence."
            )
        elif llr >= LLR_POSITIVE:
            lines.append(
                f"LLR {llr:.3f} does not penalize the alternate allele, so sequence-only support is limited."
            )

    kl_mean = row.get("MLM_KL_mean", np.nan)
    if not _is_missing(kl_mean):
        kl_mean = float(kl_mean)
        if kl_mean >= KL_STRONG:
            lines.append(
                f"Mean KL {kl_mean:.3f} indicates a pronounced redistribution of token probabilities around the variant."
            )
        elif kl_mean >= KL_MODERATE:
            lines.append(
                f"Mean KL {kl_mean:.3f} indicates moderate local sequence perturbation."
            )

    if variant_type == "Indel":
        emb_cosine = row.get("EMB_cosine_dist", np.nan)
        emb_l2 = row.get("EMB_l2_dist", np.nan)
        if not _is_missing(emb_cosine) or not _is_missing(emb_l2):
            lines.append(
                "Indel embedding distances are available as supportive context: "
                f"cosine={_fmt_value(emb_cosine)}, L2={_fmt_value(emb_l2)}."
            )

    return lines


def build_signal_interpretation(
    row: pd.Series,
    ranked: List[Dict],
    variant_type: str,
) -> str:
    """Create a short deterministic interpretation panel."""
    gene_name = row.get("gene_name", "Intergenic") or "Intergenic"
    region_class = row.get("region_class", "OTHER")
    if str(gene_name).startswith("N/A (non-human)") or str(region_class) == "NON_HUMAN":
        context_anchor = "non-human BED + sequence outputs"
    else:
        context_anchor = f"{gene_name} / {region_class}"

    if not ranked:
        return (
            "### Rule-Based Signal Interpretation\n\n"
            "No ranked BED or BigWig signals available for rule-based interpretation.\n\n"
            "**Note:** The MAGI score is computed separately from bundled baseline statistics and is shown in the Variant Summary rather than in this panel."
        )

    mechanism, rationale = _primary_mechanism(ranked, row, variant_type)
    evidence_lines = []
    evidence_lines.extend(_bed_evidence_lines(ranked))
    evidence_lines.extend(_bw_evidence_lines(ranked))
    evidence_lines.extend(_sequence_evidence_lines(row, variant_type))

    if not evidence_lines:
        evidence_lines.append(
            "The current ranked outputs are weak, so this should be treated as a low-confidence summary only."
        )

    bullet_block = "\n".join(f"- {line}" for line in evidence_lines[:5])

    return f"""
### Rule-Based Signal Interpretation

**Primary hypothesis:** {mechanism.capitalize()}  
**Context anchor:** {context_anchor}  
**Why this is suggested:** {rationale}

**Top evidence**
{bullet_block}
""".strip()
