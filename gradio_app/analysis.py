#!/usr/bin/env python3
"""
Analysis and visualization module for the MAGI Gradio app.

Adapted from elegant_solution.py for the app.

Provides:
- Impact score computation (top-K mean absolute delta)
- Feature summarization with direction labels
- Fingerprint-style plots for ranked signals
- BigWig track description mapping

Usage:
    from analysis import compute_impact_scores, make_fingerprint_plot
    df = compute_impact_scores(df)
    ranked = rank_top_disrupted_tracks(row, bed_names, bw_names)
    fig = make_fingerprint_plot(ranked, top_k=15)
"""

import re
import warnings
from io import StringIO
from pathlib import Path
from typing import List, Tuple, Optional, Dict, Any

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

# Same colours as tracks.py (_CLR_GAIN, _CLR_LOSS).
INCREASE_COLOR, DECREASE_COLOR = "#d73027", "#2166ac"


BASE_DIR = Path(__file__).parent
DATA_DIR = BASE_DIR / "data"
MAGI_BASELINE_FILE = DATA_DIR / "magi_baseline_stats.csv"
_MAGI_BASELINE_CACHE: Optional[Dict[str, Dict[str, pd.Series]]] = None

MLM_SIGNAL_SPECS = [
    ("LLR", "LLR", True),
    ("MLM_logprob_delta", "Log-prob Δ", True),
    ("MLM_Delta", "MLM Δ", True),
    ("MLM_KL_mean", "KL mean", False),
    ("MLM_KL_max", "KL max", False),
    ("EMB_cosine_dist", "Embedding cosine dist", False),
    ("EMB_l2_dist", "Embedding L2 dist", False),
    ("EMB_max_pos_dist", "Embedding max-pos dist", False),
    ("EMB_mean_pos_dist", "Embedding mean-pos dist", False),
]


# ============================================================================
# IMPACT SCORING
# ============================================================================
def identify_delta_columns(df: pd.DataFrame) -> Tuple[List[str], List[str]]:
    """
    Identify BED and BigWig delta columns in DataFrame.

    Returns:
        (bed_delta_cols, bw_delta_cols)
    """
    delta_bed_cols = [c for c in df.columns if c.startswith("D_BED_")]
    delta_bw_cols = [c for c in df.columns if c.startswith("D_BW_")]
    return delta_bed_cols, delta_bw_cols


def _top_k_mean(values: pd.DataFrame, k: int) -> np.ndarray:
    """Per row, the mean of the k largest |values|, skipping missing ones (NaN if none)."""
    if values.shape[1] == 0:
        return np.full(len(values), np.nan)
    top = -np.sort(-np.abs(values.to_numpy(dtype=float)), axis=1)[:, :k]  # NaN sorts last
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN rows
        return np.nanmean(top, axis=1)


def compute_impact_scores(
    df: pd.DataFrame,
    bed_k: int = 3,
    bw_k: int = 10,
    magi_baseline: Optional[Dict[str, Dict[str, pd.Series]]] = None,
) -> pd.DataFrame:
    """
    Compute impact scores from delta columns.

    Impact_Score_BED: mean of top-K largest absolute BED deltas
    Impact_Score_BW: mean of top-K largest absolute BigWig deltas

    Args:
        df: DataFrame with D_BED_* and D_BW_* columns
        bed_k: Number of top BED deltas to average
        bw_k: Number of top BigWig deltas to average

    Returns:
        DataFrame with added Impact_Score_BED, Impact_Score_BW, and
        Global_z_sum_log columns
    """
    df = df.copy()
    bed_cols, bw_cols = identify_delta_columns(df)

    df["Impact_Score_BED"] = _top_k_mean(df[bed_cols], bed_k)
    df["Impact_Score_BW"] = _top_k_mean(df[bw_cols], bw_k)

    baseline = magi_baseline if magi_baseline is not None else load_magi_baseline()
    if baseline:
        df["Global_z_sum_log"] = df.apply(
            lambda row: compute_global_z_sum_log(row, baseline), axis=1
        )
    else:
        df["Global_z_sum_log"] = np.nan

    return df


def _normalize_variant_type_key(
    value: Optional[str],
    row: Optional[pd.Series] = None,
) -> str:
    """Normalize variant-type labels for MAGI baseline lookup."""
    text = (
        str(value).strip().lower() if value is not None and str(value).strip() else ""
    )
    if text in {"snp", "snv", "single nucleotide variant"}:
        return "snp"
    if text in {"deletion", "del"} or ("deletion" in text and "insert" not in text):
        return "deletion"
    if text in {"insertion", "ins"} or "insertion" in text:
        return "insertion"
    if text in {"indel", "delins"} or "delins" in text:
        return "indel"

    if row is not None:
        ref = str(row.get("ref", "") or "")
        alt = str(row.get("alt", "") or "")
        if len(ref) == 1 and len(alt) == 1:
            return "snp"
        if len(ref) > len(alt):
            return "deletion"
        if len(alt) > len(ref):
            return "insertion"
        indel_size = row.get("indel_size", np.nan)
        if pd.notna(indel_size) and float(indel_size) != 0:
            return "indel"

    return "indel"


def load_magi_baseline(
    path: Path = MAGI_BASELINE_FILE,
) -> Dict[str, Dict[str, pd.Series]]:
    """Load cached benign baseline stats used for MAGI z-scoring."""
    global _MAGI_BASELINE_CACHE

    if _MAGI_BASELINE_CACHE is not None:
        return _MAGI_BASELINE_CACHE
    if not path.exists():
        _MAGI_BASELINE_CACHE = {}
        return _MAGI_BASELINE_CACHE

    stats_df = pd.read_csv(path)
    baseline: Dict[str, Dict[str, pd.Series]] = {}
    for variant_type, subset in stats_df.groupby("variant_type"):
        key = str(variant_type).strip().lower()
        # The CSV lists "indel" twice: first the pooled benign-indel background used in
        # the paper, then ClinVar's small "Indel" (delins) subtype. Keep the pooled rows.
        subset = subset.drop_duplicates("delta_col")
        baseline[key] = {
            "mean": pd.Series(
                subset["mean"].astype(float).to_numpy(),
                index=subset["delta_col"].astype(str),
            ),
            "std": pd.Series(
                subset["std"].astype(float).to_numpy(),
                index=subset["delta_col"].astype(str),
            ),
        }

    _MAGI_BASELINE_CACHE = baseline
    return baseline


def compute_global_z_sum_log(
    row: pd.Series,
    baseline: Optional[Dict[str, Dict[str, pd.Series]]] = None,
    variant_type: Optional[str] = None,
) -> float:
    """Compute MAGI `Global_z_sum_log` from BED and BigWig delta columns."""
    baseline = baseline if baseline is not None else load_magi_baseline()
    if not baseline:
        return np.nan

    variant_key = _normalize_variant_type_key(
        variant_type if variant_type is not None else row.get("variant_type"),
        row=row,
    )
    lookup_order = [variant_key]
    if variant_key != "snp":
        lookup_order.append("indel")

    stats = None
    for key in lookup_order:
        stats = baseline.get(key)
        if stats:
            break
    if not stats:
        return np.nan

    delta_cols = [
        col
        for col in row.index
        if (col.startswith("D_BED_") or col.startswith("D_BW_"))
        and not pd.isna(row[col])
    ]
    if not delta_cols:
        return np.nan

    mean_series = stats["mean"]
    std_series = stats["std"]
    present_cols = [
        col
        for col in delta_cols
        if col in mean_series.index and col in std_series.index
    ]
    if not present_cols:
        return np.nan

    values = np.asarray([float(row[col]) for col in present_cols], dtype=np.float64)
    mu = mean_series.reindex(present_cols).to_numpy(dtype=np.float64)
    sigma = std_series.reindex(present_cols).to_numpy(dtype=np.float64)
    sigma = np.where(np.isfinite(sigma) & (sigma >= 1e-8), sigma, 1.0)

    z_scores = (values - mu) / sigma
    z_scores[~np.isfinite(z_scores)] = np.nan
    if not np.isfinite(z_scores).any():
        return np.nan

    return float(np.nansum(np.log1p(np.abs(z_scores))))


def extract_top_summary_signals(
    row: pd.Series,
    ranked: List[Dict[str, Any]],
    min_abs_threshold: float = 0.03,
    max_per_source: int = 5,
) -> Dict[str, List[Dict[str, Any]]]:
    """Extract compact top BED, BigWig, and MLM signals for the summary card."""
    summary = {"bed": [], "bigwig": [], "mlm": []}

    strong = [item for item in ranked if abs(float(item.get("delta", 0.0))) >= min_abs_threshold]
    for item in collapse_same_label(strong):
        payload = {
            "label": item.get("display_name", item.get("track_id", "")),
            "track_id": item.get("track_id", ""),
            "delta": float(item.get("delta", np.nan)),
            "ref_val": item.get("ref_val", np.nan),
            "alt_val": item.get("alt_val", np.nan),
        }
        if item.get("track_type") == "BED" and len(summary["bed"]) < max_per_source:
            summary["bed"].append(payload)
        if (
            item.get("track_type") == "BigWig"
            and len(summary["bigwig"]) < max_per_source
        ):
            summary["bigwig"].append(payload)
        if (
            len(summary["bed"]) >= max_per_source
            and len(summary["bigwig"]) >= max_per_source
        ):
            break

    mlm_items: List[Dict[str, Any]] = []
    for column, label, signed in MLM_SIGNAL_SPECS:
        if column not in row.index or pd.isna(row[column]):
            continue
        value = float(row[column])
        magnitude = abs(value)
        if magnitude < min_abs_threshold:
            continue
        mlm_items.append(
            {
                "label": label,
                "column": column,
                "value": value,
                "magnitude": magnitude,
                "signed": signed,
            }
        )
    mlm_items.sort(key=lambda item: item["magnitude"], reverse=True)
    summary["mlm"] = mlm_items[:max_per_source]
    return summary






def _clean_part(s: str) -> str:
    """Strip whitespace, trailing/leading commas, and collapse double commas."""
    s = s.strip().strip(",").strip()
    # collapse repeated commas with optional spaces
    import re
    s = re.sub(r",\s*,", ",", s)
    return s


_EMPTY_TARGETS = {"", "nan", "none", "n/a", "na", "null"}


def _resolve_bw_name(
    track_id: str,
    metadata_df: Optional[pd.DataFrame] = None,
    metadata_dict: Optional[Dict[str, Dict[str, str]]] = None,
    max_len: int = 55,
) -> str:
    """Resolve BigWig track_id → human-readable display name."""
    if metadata_dict:
        meta = metadata_dict.get(track_id)
        if meta:
            parts = [
                _clean_part(p)
                for p in [
                    meta.get("tissue", ""),
                    meta.get("assay", ""),
                    meta.get("target", ""),
                ]
                if _clean_part(p) and p.strip().lower() not in _EMPTY_TARGETS
            ]
            if parts:
                name = " | ".join(parts)
                return name if len(name) <= max_len else name[: max_len - 1].rstrip(" |,") + "…"

    if metadata_df is not None:
        rows = metadata_df[metadata_df["file_id"] == track_id]
        if not rows.empty:
            r = rows.iloc[0]
            parts = [
                _clean_part(str(p))
                for p in [
                    r.get("tissue", ""),
                    r.get("assay", ""),
                    r.get("experiment_target", ""),
                ]
                if pd.notna(p) and _clean_part(str(p)) and str(p).strip().lower() not in _EMPTY_TARGETS
            ]
            if parts:
                name = " | ".join(parts)
                return name if len(name) <= max_len else name[: max_len - 1].rstrip(" |,") + "…"

    return track_id[:40]


def rank_top_disrupted_tracks(
    row: pd.Series,
    bed_names: List[str],
    bw_names: Optional[List[str]] = None,
    metadata_df: Optional[pd.DataFrame] = None,
    metadata_dict: Optional[Dict[str, Dict[str, str]]] = None,
    top_k: Optional[int] = None,
) -> List[Dict]:
    """
    Single-source ranking of the most disrupted tracks across BED + BigWig.

    Returns an ordered list (by |delta| descending) of dicts:
        {track_id, display_name, delta, track_type ("BED"/"BigWig"),
         ref_val, alt_val}
    """
    items: List[Dict] = []

    for name in bed_names:
        d_col = f"D_BED_{name}"
        r_col = f"REF_BED_{name}"
        if d_col not in row.index or pd.isna(row[d_col]):
            continue
        delta = float(row[d_col])
        ref_v = (
            float(row[r_col])
            if r_col in row.index and not pd.isna(row[r_col])
            else np.nan
        )
        items.append(
            {
                "track_id": name,
                "display_name": name,
                "delta": delta,
                "track_type": "BED",
                "ref_val": ref_v,
                "alt_val": ref_v + delta if not np.isnan(ref_v) else np.nan,
            }
        )

    if bw_names:
        for track_id in bw_names:
            d_col = f"D_BW_{track_id}"
            r_col = f"REF_BW_{track_id}"
            if d_col not in row.index or pd.isna(row[d_col]):
                continue
            delta = float(row[d_col])
            ref_v = (
                float(row[r_col])
                if r_col in row.index and not pd.isna(row[r_col])
                else np.nan
            )
            items.append(
                {
                    "track_id": track_id,
                    "display_name": _resolve_bw_name(
                        track_id, metadata_df, metadata_dict
                    ),
                    "delta": delta,
                    "track_type": "BigWig",
                    "ref_val": ref_v,
                    "alt_val": ref_v + delta if not np.isnan(ref_v) else np.nan,
                }
            )

    items.sort(key=lambda x: abs(x["delta"]), reverse=True)
    for idx, item in enumerate(items, start=1):
        item["abs_delta"] = abs(item["delta"])
        item["rank"] = idx

    if top_k is None:
        return items
    return items[:top_k]


def build_top_track_table(
    ranked: List[Dict],
    max_rows: int = 15,
    min_rows_by_type: Optional[Dict[str, int]] = None,
) -> pd.DataFrame:
    """Build a single merged top-tracks table from the unified ranking."""
    if not ranked:
        return pd.DataFrame(
            [
                {
                    "Track": "No disruptions detected",
                    "Type": "",
                    "REF": "",
                    "ALT": "",
                    "Δ": "",
                    "Direction": "",
                }
            ]
        )

    min_rows_by_type = min_rows_by_type or {"BED": 4}
    max_rows = max(max_rows, sum(min_rows_by_type.values()))

    forced_keys = set()
    for track_type, min_rows in min_rows_by_type.items():
        count = 0
        for item in ranked:
            if item["track_type"] != track_type:
                continue
            forced_keys.add((item["track_type"], item["track_id"]))
            count += 1
            if count >= min_rows:
                break

    selected = []
    selected_keys = set()
    for item in ranked:
        key = (item["track_type"], item["track_id"])
        if key in forced_keys and key not in selected_keys:
            selected.append(item)
            selected_keys.add(key)

    for item in ranked:
        key = (item["track_type"], item["track_id"])
        if key in selected_keys:
            continue
        if len(selected) >= max_rows:
            break
        selected.append(item)
        selected_keys.add(key)

    selected.sort(key=lambda item: item.get("rank", 10**9))

    rows = []
    for item in selected[:max_rows]:
        ref_v = item["ref_val"]
        alt_v = item["alt_val"]
        rows.append(
            {
                "Track": item["display_name"],
                "ID": item["track_id"] if item["track_type"] == "BigWig" else "",
                "Type": item["track_type"],
                "REF": f"{ref_v:.4f}" if not np.isnan(ref_v) else "N/A",
                "ALT": f"{alt_v:.4f}" if not np.isnan(alt_v) else "N/A",
                "Δ": f"{item['delta']:+.4f}",
                "Direction": "Increase" if item["delta"] > 0 else "Decrease",
            }
        )
    return pd.DataFrame(rows)


# ============================================================================
# VISUALIZATION
# ============================================================================
def collapse_same_label(items: List[Dict]) -> List[Dict]:
    """One entry per display name: the first (largest) one, labelled with how many tracks share the name.

    Many BigWig experiments share a tissue and assay (e.g. 22 heart DNase-seq tracks).
    """
    counts: Dict[str, int] = {}
    for item in items:
        counts[item["display_name"]] = counts.get(item["display_name"], 0) + 1
    kept, seen = [], set()
    for item in items:
        name = item["display_name"]
        if name in seen:
            continue
        seen.add(name)
        kept.append({**item, "display_name": f"{name} ({counts[name]} tracks)" if counts[name] > 1 else name})
    return kept


def make_fingerprint_plot(ranked: List[Dict], top_k: int = 8) -> go.Figure:
    """Largest increases and largest decreases (top_k each, from rank_top_disrupted_tracks) as two bar panels."""
    groups = [
        (title, collapse_same_label([item for item in ranked if (item["delta"] > 0) == up])[:top_k], color)
        for title, up, color in (("Largest increases (ALT > REF)", True, INCREASE_COLOR),
                                 ("Largest decreases (ALT < REF)", False, DECREASE_COLOR))
    ]
    groups = [g for g in groups if g[1]]
    if not groups:
        fig = go.Figure()
        fig.add_annotation(text="No feature data available", showarrow=False, font_size=14)
        fig.update_xaxes(visible=False)
        fig.update_yaxes(visible=False)
        return fig.update_layout(template="plotly_white", height=200)

    fig = make_subplots(rows=len(groups), cols=1, subplot_titles=[title for title, _, _ in groups],
                        row_heights=[len(items) for _, items, _ in groups], vertical_spacing=0.12)
    for r, (_, items, color) in enumerate(groups, start=1):
        rows = list(range(len(items)))  # by index, so two tracks with the same label stay separate bars
        fig.add_trace(go.Bar(
            orientation="h", marker_color=color, showlegend=False,
            y=rows, x=[item["delta"] for item in items],
            hovertext=[item["display_name"] for item in items],
            customdata=[[item["track_type"], item.get("ref_val", np.nan), item.get("alt_val", np.nan)] for item in items],
            hovertemplate="<b>%{hovertext}</b> (%{customdata[0]})<br>REF %{customdata[1]:.3f} → ALT %{customdata[2]:.3f}"
                          "<br>Δ %{x:+.3f}<extra></extra>",
        ), row=r, col=1)
        fig.update_yaxes(tickvals=rows, ticktext=[item["display_name"] for item in items],
                         autorange="reversed", automargin=True, row=r, col=1)
        fig.update_xaxes(zeroline=True, zerolinecolor="#444", zerolinewidth=1, row=r, col=1)
    fig.update_xaxes(title_text="Δ NT track score (ALT − REF)", row=len(groups), col=1)
    fig.update_annotations(x=0, xanchor="left", font_size=13)  # panel titles, left-aligned
    n_bars = sum(len(items) for _, items, _ in groups)
    return fig.update_layout(template="plotly_white", barcornerradius=3, bargap=0.25,
                             height=70 + 26 * n_bars + 50 * len(groups), margin=dict(l=10, r=10, t=40, b=40))


def read_variants(file, text) -> pd.DataFrame:
    """Read chrom, pos, ref, alt from an uploaded CSV/TSV/VCF or pasted lines.

    A header row is optional; without one the first four columns are
    chrom, pos, ref, alt. VCF headers (#CHROM POS ID REF ALT) work as is.
    """
    if file is not None:
        text = Path(file).read_text(encoding="utf-8-sig")  # drops the BOM Excel adds
    lines = [line for line in (text or "").splitlines() if line.strip() and not line.startswith("##")]
    if not lines:
        raise ValueError("No variants given: upload a file or paste variants.")
    sep = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else r"\s+")
    aliases = {"chr": "chrom", "chromosome": "chrom", "position": "pos"}
    first = [t.strip() for t in re.split(sep, lines[0].lstrip("#").strip().lower())]
    has_header = "pos" in [aliases.get(t, t) for t in first]
    df = pd.read_csv(StringIO("\n".join(lines)), sep=sep, engine="python", dtype=str, skipinitialspace=True,
                     header=0 if has_header else None)
    if has_header:
        names = (str(c).lstrip("#").strip().lower() for c in df.columns)
        df.columns = [aliases.get(c, c) for c in names]
    else:
        if df.shape[1] < 4:
            raise ValueError("Each line needs chrom, pos, ref and alt.")
        df = df.iloc[:, :4].set_axis(["chrom", "pos", "ref", "alt"], axis=1)
    missing = {"chrom", "pos", "ref", "alt"} - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns: {', '.join(sorted(missing))}")
    if df.empty:
        raise ValueError("No variants given: upload a file or paste variants.")
    # One row per ALT allele for multi-allelic VCF lines.
    return df[["chrom", "pos", "ref", "alt"]].assign(alt=df["alt"].str.split(",")).explode("alt", ignore_index=True)


# Full-results column -> batch summary heading, in display order.
SUMMARY_COLUMNS = {
    "gene_name": "Gene", "region_class": "Region", "clinvar_class": "ClinVar class", "omia_phenotype": "OMIA",
    "indel_size": "Length change", "NT_Mechanism": "Mechanism", "NT_Trigger": "Trigger",
    "Global_z_sum_log": "MAGI score", "Impact_Score_BED": "BED impact", "Impact_Score_BW": "BigWig impact",
    "LLR": "LLR", "MLM_KL_mean": "KL mean", "fetch_error": "Note",
}


def format_summary_table(df: pd.DataFrame) -> pd.DataFrame:
    """Readable per-variant summary for the batch preview and summary CSV; empty columns dropped."""
    out = pd.DataFrame({"Variant": df["chrom"].astype(str) + ":" + df["pos"].astype(str) + " "
                        + df["ref"].astype(str) + ">" + df["alt"].astype(str)})
    for col, name in SUMMARY_COLUMNS.items():
        if col in df.columns and df[col].notna().any():
            out[name] = df[col]
    if "NT_Scored" in df.columns:
        # Rows without usable inputs (e.g. REF mismatch) get no mechanism, not UNCERTAIN_SIGNIFICANCE.
        out.loc[~df["NT_Scored"].astype(bool), out.columns.intersection(["Mechanism", "Trigger"])] = ""
    return out.round({"MAGI score": 1, "BED impact": 3, "BigWig impact": 3, "LLR": 3, "KL mean": 3})
