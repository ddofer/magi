#!/usr/bin/env python3
"""
MAGI Variant Interpreter - Gradio Web Interface
===============================================
Interactive web app for scoring and summarizing the predicted effects of
human genomic variants.

The app uses the external NTv3 foundation model together with MAGI scoring,
annotation, and interpretation layers.

Usage:
    python app.py

For HuggingFace Spaces deployment with ZeroGPU:
    Uses @spaces.GPU decorator for GPU bursting
"""

import gzip
import json
import os
import pickle
import threading
import warnings
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from tempfile import gettempdir
from time import perf_counter

# Defensive monkey-patch for gradio_client schema bug: get_type() crashes with
# "TypeError: argument of type 'bool' is not iterable" when JSON Schema
# additionalProperties is a bool. Breaks the /info endpoint and surfaces in the
# UI as "Error: No API found". Patch must run before `import gradio`.
try:
    import gradio_client.utils as _gc_utils

    _orig_get_type = _gc_utils.get_type

    def _safe_get_type(schema):
        if not isinstance(schema, dict):
            return "Any"
        return _orig_get_type(schema)

    _gc_utils.get_type = _safe_get_type

    _orig_json_schema_to_python_type = _gc_utils._json_schema_to_python_type

    def _safe_json_schema_to_python_type(schema, defs=None):
        if not isinstance(schema, dict):
            return "Any"
        return _orig_json_schema_to_python_type(schema, defs)

    _gc_utils._json_schema_to_python_type = _safe_json_schema_to_python_type
except Exception:
    pass

import torch
import gradio as gr
import pyarrow.parquet as pq
import pandas as pd
import numpy as np

# Import our modules
import inference as _inference
from inference import (
    CONTEXT_LEN,
    predict_variants,
    load_model_and_resources,
    _MODEL_CACHE,
    SUPPORTED_UI_SPECIES,
)
from annotation import annotate_dataframe, load_mane_data
from analysis import (
    rank_top_disrupted_tracks,
    build_top_track_table,
    compute_impact_scores,
    make_fingerprint_plot,
    format_summary_table,
    read_variants,
    extract_top_summary_signals,
)
from tracks import generate_region_tracks_plot, plotted_tracks, slim_profiles
from interpretation import _mechanism_label, assign_app_mechanisms, render_app_mechanism

# Suppress warnings for cleaner UI
warnings.filterwarnings("ignore")

CUSTOM_CSS = """
.variant-header, .variant-header * { color: white !important; }
.variant-header {
    background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
    color: white;
    padding: 2rem;
    border-radius: 10px;
    margin-bottom: 2rem;
}
.magi-table { max-height: 600px; overflow: auto; }
.magi-table table { border-collapse: collapse; width: 100%; font-size: 0.9em; }
.magi-table th, .magi-table td { padding: 4px 10px; text-align: left; border-bottom: 1px solid var(--border-color-primary); }
.magi-table th { position: sticky; top: 0; background: var(--background-fill-secondary); }
.metric-card {
    background: #f8f9fa;
    padding: 1rem;
    border-radius: 8px;
    border-left: 4px solid #667eea;
}
"""

# ============================================================================
# CONFIGURATION
# ============================================================================
BASE_DIR = Path(__file__).parent
DATA_DIR = BASE_DIR / "data"
METADATA_FILE = DATA_DIR / "functional_tracks_metadata_human.csv"
# Downloads go to the temp folder (Gradio serves it), not the app folder.
OUTPUT_DIR = Path(gettempdir()) / "magi_outputs"
OUTPUT_DIR.mkdir(exist_ok=True)
# Model outputs for EXAMPLE_VARIANTS, written by precompute_examples.py.
EXAMPLE_RESULTS_FILE = DATA_DIR / "example_results.pkl.gz"
# Results of earlier runs (ClinVar, OMIA animals), written by build_saved_results.py.
SAVED_FILE = DATA_DIR / "saved_results.parquet"
TRACK_VIEW_RADIUS_BP = 128  # region view opens at +/- this; users zoom in the browser
PLOT_TRACK_LIMIT = 50
CHROMOSOME_CHOICES = {
    "human": [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"],
    "felis_catus": [
        "A1", "A2", "A3", "B1", "B2", "B3", "B4", "C1", "C2",
        "D1", "D2", "D3", "D4", "E1", "E2", "E3", "F1", "F2", "X",
    ],
}


def _chromosome_choices(species):
    """Dropdown choices: the fixed lists above, else the species' Ensembl chromosomes (cached)."""
    return CHROMOSOME_CHOICES.get(species) or _inference.fetch_karyotype(species) or []


def _html_table(df):
    """A plain scrolling table. Gradio's DataFrame froze the page in the browser."""
    return f'<div class="magi-table">{df.to_html(index=False, border=0, escape=True)}</div>'


def _pick_species(species):
    """Chromosome list and first value for a species the user picked."""
    choices = _chromosome_choices(species)
    return gr.update(choices=choices, value=choices[0] if choices else "")


ANNOTATION_FLAGS = [
    "gene",
    "mRNA",
    "mRNA_promoter",
    "mRNA_exon",
    "coding_sequence",
    "start_codon",
    "stop_codon",
    "five_prime_UTR",
    "three_prime_UTR",
    "mRNA_intron",
    "mRNA_splice",
    "lncRNA",
    "lncRNA_promoter",
    "lncRNA_exon",
    "snRNA",
    "snRNA_promoter",
    "snRNA_exon",
    "antisenseRNA",
    "antisenseRNA_promoter",
    "antisenseRNA_exon",
    "telomeraseRNA",
    "telomeraseRNA_promoter",
    "telomeraseRNA_exon",
    "RNaseMRPRNA",
    "RNaseMRPRNA_promoter",
    "RNaseMRPRNA_exon",
    "snoRNA",
    "snoRNA_promoter",
    "snoRNA_exon",
    "other",
]


def _is_human_species(species: str) -> bool:
    return str(species).strip() == "human"


def _species_label(species: str) -> str:
    return SUPPORTED_UI_SPECIES.get(
        str(species).strip(), str(species).replace("_", " ").title()
    )


def _apply_species_annotations(results_df: pd.DataFrame, species: str) -> pd.DataFrame:
    if _is_human_species(species):
        return annotate_dataframe(results_df)

    annotated = results_df.copy()
    for col in ANNOTATION_FLAGS:
        annotated[col] = 0
    annotated["transcript_set"] = [set() for _ in range(len(annotated))]
    annotated["promoter_transcript_set"] = [set() for _ in range(len(annotated))]
    annotated["region"] = "non_human_unavailable"
    annotated["region_class"] = "NON_HUMAN"
    annotated["gene_name"] = "N/A (non-human)"
    return annotated


def _prepare_results(df, species):
    # Saved rows carry their own window and a MAGI score computed from all tracks.
    saved = df.filter(["Global_z_sum_log", "analysis_window_bp"])
    df = _apply_species_annotations(df, species)
    has_score = saved.get("Global_z_sum_log", pd.Series(np.nan, index=df.index)).notna()
    df = pd.concat([
        compute_impact_scores(df[rows], magi_baseline=b)  # human baseline for every species; {} skips it
        for rows, b in ((~has_score, None), (has_score, {}))
        if rows.any()
    ]).loc[df.index]
    if has_score.any():
        df.loc[has_score, "Global_z_sum_log"] = saved.loc[has_score, "Global_z_sum_log"]
    window = saved.get("analysis_window_bp", pd.Series(np.nan, index=df.index))
    df["analysis_window_bp"] = window.fillna(CONTEXT_LEN).astype(int)
    df["indel_length_mod3"] = df["indel_size"].abs() % 3
    return assign_app_mechanisms(df, human=_is_human_species(species))


def predict_single_variant_ui(species, chrom, pos, ref, alt):
    """UI wrapper: the engine's outputs, a reset track filter, the plot state, and the region view's visibility."""
    start = perf_counter()
    *outputs, plot_state = predict_single_variant(species, chrom, pos, ref, alt)
    filter_update = gr.update(value="All")
    if plot_state:
        plot_state = {**plot_state, "ranked": plotted_tracks(plot_state["ranked"], PLOT_TRACK_LIMIT)}
        types = sorted({r["track_type"] for r in plot_state["ranked"]})
        filter_update = gr.update(value="All", choices=["All", *types])
        print(f"MAGI response ready in {perf_counter() - start:.2f}s")
    # Saved results have no track profiles; hide the empty region view.
    return (*outputs, filter_update, plot_state, gr.update(visible=outputs[4] is not None))


def _update_region_filter(plot_state, track_filter="All"):
    """Re-render the region view for one track type."""
    if not plot_state:
        return None
    ranked = plot_state["ranked"]
    if track_filter and track_filter != "All":
        ranked = [r for r in ranked if r["track_type"] == track_filter]
    return generate_region_tracks_plot(
        ranked_tracks=ranked, max_ranked_tracks=10,
        visible_radius_bp=TRACK_VIEW_RADIUS_BP, profiles=plot_state["profiles"],
    )


def predict_single_variant_wrapper(species, chrom, pos, ref, alt):
    """Wrapper with ZeroGPU decorator if available."""
    return predict_single_variant_ui(species, chrom, pos, ref, alt)


# Check if running on HuggingFace Spaces with ZeroGPU
try:
    import spaces

    HAS_SPACES = True
    print("\u2705 Running with HuggingFace Spaces ZeroGPU support")
except ImportError:
    spaces = None
    HAS_SPACES = False
    print("\u26a0\ufe0f  Not running on HuggingFace Spaces - using local GPU/CPU")


# Apply decorators if available
if HAS_SPACES and spaces is not None:
    predict_single_variant_wrapper = spaces.GPU(predict_single_variant_wrapper)

# Device selection: prefer CUDA if available, fall back to CPU
if os.environ.get("SPACES_GPU") or (HAS_SPACES and torch.cuda.is_available()):
    DEVICE = "cuda"
elif torch.cuda.is_available():
    DEVICE = "cuda"
else:
    DEVICE = "cpu"
print(f"⚙️  Using device: {DEVICE}")

# Load metadata for BigWig track descriptions
TRACK_METADATA = pd.read_csv(METADATA_FILE)

# Pre-build metadata lookup dictionary for O(1) access
TRACK_META_DICT = {
    row["file_id"]: {
        "tissue": str(row.get("tissue", "") or ""),
        "assay": str(row.get("assay", "") or ""),
        "target": str(row.get("experiment_target", "") or ""),
    }
    for _, row in TRACK_METADATA.iterrows()
}


# Built-in example variants shown in the UI.
# Human examples, saved by precompute_examples.py; the first is the default shown on page load.
EXAMPLE_VARIANTS = [
    ("human", "chr13", 32340300, "GT", "G"),     # BRCA2 c.5946delT (6174delT)
    ("human", "chr7", 117559590, "ATCT", "A"),   # CFTR F508del (p.Phe508del)
    ("human", "chr17", 7675088, "C", "T"),       # TP53 R175H
    ("human", "chr11", 5227002, "T", "A"),       # HBB E6V (sickle cell)
    ("human", "chr17", 43092418, "T", "C"),      # BRCA1 rs16941 (benign)
    ("human", "chr10", 80274599, "C", "T"),      # MAT1A p.Gly336Arg (paper Fig. 5d)
    ("human", "chr17", 31229232, "C", "G"),      # NF1 exonic SNV creating a splice donor
    ("human", "chr11", 31802703, "C", "G"),      # PAX6 cryptic exon (aniridia)
    ("human", "chr7", 94401620, "G", "A"),       # COL1A2 exonic donor loss (osteogenesis imperfecta)
    ("human", "chr5", 70946126, "A", "G"),       # SMN1 cryptic donor; SMN2 is a near-identical copy
    ("human", "chr16", 2092954, "C", "T"),       # PKD1 donor loss; PKD1 has six pseudogenes
    ("human", "chr2", 232543029, "CCT", "C"),    # CHRNG frameshift (Escobar syndrome)
]
# Examples list in the UI: the human ones plus saved OMIA animal variants, with short labels.
UI_EXAMPLES = [
    ("BRCA2 6174delT · hereditary breast cancer", EXAMPLE_VARIANTS[0]),
    ("CFTR F508del · cystic fibrosis", EXAMPLE_VARIANTS[1]),
    ("TP53 R175H · cancer hotspot", EXAMPLE_VARIANTS[2]),
    ("HBB E6V · sickle cell", EXAMPLE_VARIANTS[3]),
    ("BRCA1 rs16941 · common, benign", EXAMPLE_VARIANTS[4]),
    ("MAT1A G336R · exon loss (paper case)", EXAMPLE_VARIANTS[5]),
    ("NF1 · cryptic splice donor", EXAMPLE_VARIANTS[6]),
    ("PAX6 · cryptic exon, aniridia", EXAMPLE_VARIANTS[7]),
    ("COL1A2 · splice loss, knock-on exon loss", EXAMPLE_VARIANTS[8]),
    ("SMN1 · cryptic donor, SMN2 copy", EXAMPLE_VARIANTS[9]),
    ("PKD1 · splice loss, pseudogene-rich gene", EXAMPLE_VARIANTS[10]),
    ("CHRNG · frameshift NMD, muscle RNA", EXAMPLE_VARIANTS[11]),
    ("Dog ABCA4 · Stargardt disease", ("canis_lupus_familiaris", "6", 55146556, "C", "CC")),
    ("Cat ABCA12 · ichthyosis", ("felis_catus", "C1", 199458884, "TG", "T")),
]


# ============================================================================
# STARTUP - LOAD MODEL AND ANNOTATION DATA
# ============================================================================
def initialize_app():
    """Load model and annotation data at startup."""
    start = perf_counter()
    print("🚀 Initializing MAGI Variant Interpreter...")
    try:
        load_model_and_resources(device=DEVICE)
        load_mane_data()
        print(f"✅ App ready in {perf_counter() - start:.2f}s")
        return True
    except Exception as e:
        print(f"❌ Model initialization failed: {e}")
        import traceback

        traceback.print_exc()
        return False


_APP_READY = initialize_app()


# ============================================================================
# UTILITY HELPERS
# ============================================================================
def _fmt(val, fmt: str = ".4f", na: str = "N/A") -> str:
    """Safely format a numeric value; return 'na' string for NaN/None."""
    if val is None or (np.isscalar(val) and pd.isna(val)):  # also NumPy float32 NaN
        return na
    try:
        return format(float(val), fmt)
    except (TypeError, ValueError):
        return na


def _top_signals_md(row, ranked, species) -> str:
    """Summary-card block: the largest BED, BigWig and sequence-model signals."""
    signals = extract_top_summary_signals(row, ranked, min_abs_threshold=0.03)
    groups = [("Top BED signals", signals["bed"])]
    if _is_human_species(species):
        groups.append(("Top BigWig signals", signals["bigwig"]))
    lines = ["#### Top signals"]
    for title, items in groups:
        lines.append(f"**{title}**")
        lines += [
            f"- {i['label']}: Δ {i['delta']:+.3f} ({_fmt(i['ref_val'], '.3f')} → {_fmt(i['alt_val'], '.3f')})"
            for i in items
        ] or ["- none with |Δ| ≥ 0.03"]
        lines.append("")
    lines.append("**Top sequence-model signals**")
    lines += [
        f"- {i['label']}: {i['value']:+.4f}" if i["signed"] else f"- {i['label']}: {i['value']:.4f}"
        for i in signals["mlm"]
    ] or ["- none with magnitude ≥ 0.03"]
    return "\n".join(lines)


def _validate_allele(allele: str) -> bool:
    """Return True if allele contains only valid nucleotide characters."""
    return bool(allele) and all(c in "ACGTNacgtn" for c in allele.strip())


# Recent model rows, so a later batch does not rerun them. Lost on restart.
_SCORED: dict = {}
_SCORED_MAX = 500


def _lookup_key(species, chrom, pos, ref, alt):
    """_variant_cache_key with one spelling per chromosome."""
    key = _variant_cache_key(species, chrom, pos, ref, alt)
    norm = _inference._normalize_ucsc_chrom if _is_human_species(species) else _inference._normalize_ensembl_chrom
    return (key[0], norm(key[1]), *key[2:])


def _remember(species, row):
    """Keep one successful model row; the first result stays until it is the oldest and the store is full."""
    error = row.get("fetch_error")
    if isinstance(error, str) and error:
        return
    _SCORED.setdefault(_lookup_key(species, row["chrom"], row["pos"], row["ref"], row["alt"]), row)
    if len(_SCORED) > _SCORED_MAX:
        _SCORED.pop(next(iter(_SCORED)), None)


def _run_model(species: str, chrom: str, pos: int, ref: str, alt: str):
    """NTv3 outputs for one variant: (raw results row, track profiles for plotting).

    Raises RuntimeError if the sequence fetch failed.
    """
    input_df = pd.DataFrame([{"chrom": chrom, "pos": int(pos), "ref": ref, "alt": alt}])
    df = predict_variants(input_df, device=DEVICE, species=species, profile_limit=PLOT_TRACK_LIMIT)
    if "fetch_error" in df.columns:
        err = df["fetch_error"].iloc[0]
        if isinstance(err, str) and err:
            raise RuntimeError(err)
    _remember(species, df.iloc[0].to_dict())
    profiles = _inference._LAST_TRACK_PROFILES  # process global; another thread may have overwritten it
    if (profiles.get("chrom"), profiles.get("pos"), profiles.get("ref"), profiles.get("alt")) != (chrom, int(pos), ref, alt):
        profiles = {}
    elif profiles:
        profiles = {**profiles, "species": species}
    return df, profiles


def _load_example_results() -> dict:
    """Saved model outputs keyed like _variant_cache_key; empty if missing or made with another window."""
    try:
        with gzip.open(EXAMPLE_RESULTS_FILE, "rb") as f:
            saved = pickle.load(f)
        if saved["context_len"] != CONTEXT_LEN:
            print(f"⚠️  Ignoring saved examples: made at {saved['context_len']} bp, app runs at {CONTEXT_LEN} bp")
            return {}
        return saved["variants"]
    except Exception as exc:  # missing, or written by incompatible library versions: run the model instead
        print(f"⚠️  No saved examples ({type(exc).__name__}: {exc})")
        return {}


def _load_saved():
    """Saved results, their (species, chrom, pos, ref, alt) index, and BigWig track names."""
    try:
        table = pq.read_table(SAVED_FILE)
        df = table.to_pandas()
        keys = zip(df["species"], df["chrom"], df["pos"], df["ref"], df["alt"])
        scored = df["Global_z_sum_log"].notna()  # a row without a score runs the model instead
        index = {key: i for i, (key, ok) in enumerate(zip(keys, scored)) if ok}
        return df, index, json.loads(table.schema.metadata[b"bw_names"])
    except Exception as exc:
        print(f"⚠️  No saved results ({type(exc).__name__}: {exc})")
        return pd.DataFrame(columns=["species"]), {}, []


SAVED_EXAMPLES = _load_example_results()
SAVED, SAVED_INDEX, SAVED_BW_NAMES = _load_saved()
print(f"📦 Saved results: {len(SAVED_EXAMPLES)} examples, {SAVED['species'].value_counts().to_dict()}")


def _saved_row(species, chrom, pos, ref, alt):
    """Raw results row (a dict) for a saved example or earlier run, or None."""
    key = _variant_cache_key(species, chrom, pos, ref, alt)
    i = SAVED_INDEX.get(_lookup_key(species, chrom, pos, ref, alt))
    if key in SAVED_EXAMPLES:
        row = dict(SAVED_EXAMPLES[key]["row"])
        if i is not None:
            row["clinvar_class"] = SAVED["clinvar_class"].iat[i]
        return row
    if i is None:
        return None
    rec = SAVED.iloc[i]
    row = rec.drop(["bw_idx", "bw_delta", "bw_ref"]).to_dict() | {"result_source": "saved"}
    for j, delta, ref_value in zip(rec["bw_idx"], rec["bw_delta"], rec["bw_ref"]):
        row[f"D_BW_{SAVED_BW_NAMES[j]}"] = delta
        row[f"REF_BW_{SAVED_BW_NAMES[j]}"] = ref_value
    return row


@lru_cache(maxsize=32)
def _cached_inference(species: str, chrom: str, pos: int, ref: str, alt: str):
    """Model outputs (saved for the examples), annotation and scoring, once per variant.

    Fetch failures raise RuntimeError and are not cached, so the user can retry.
    """
    start = perf_counter()
    saved = _saved_row(species, chrom, pos, ref, alt)
    if saved is not None:  # earlier-run rows have no track profiles
        df = pd.DataFrame([saved])
        profiles = SAVED_EXAMPLES.get(_variant_cache_key(species, chrom, pos, ref, alt), {}).get("profiles", {})
    else:
        df, profiles = _run_model(species, chrom, pos, ref, alt)
    df = _prepare_results(df, species)
    ranked = _rank_tracks(df.iloc[0], species)
    print(f"MAGI analysis ready in {perf_counter() - start:.2f}s")
    return df, ranked, slim_profiles(profiles, ranked, max_tracks=PLOT_TRACK_LIMIT) if profiles else {}


def _rank_tracks(row, species):
    bed_names = _MODEL_CACHE.get("bed_names", [])
    bw_names_selected = _MODEL_CACHE.get("selected_bw_indices", [])
    bw_names_all = _MODEL_CACHE.get("bigwig_names", [])
    bw_names_filtered = (
        [bw_names_all[i] for i in bw_names_selected]
        if _is_human_species(species) and bw_names_selected and bw_names_all
        else None
    )
    return rank_top_disrupted_tracks(
        row,
        bed_names,
        bw_names_filtered,
        metadata_df=TRACK_METADATA,
        metadata_dict=TRACK_META_DICT,
        top_k=None,
    )


# ----------------------------------------------------------------------------
# Full-output cache: maps (species, chrom, pos, ref, alt) → the complete
# return tuple of predict_single_variant() (markdown, figures, dataframes,
# file paths, ranked list). A cache hit skips ALL post-processing —
# plot builds, table builds, CSV write.
# Errors are NOT stored, so retries still hit the cold path.
# ----------------------------------------------------------------------------
_FULL_OUTPUT_CACHE: dict = {}
_FULL_OUTPUT_LOCK = threading.Lock()
_FULL_OUTPUT_MAX = 32


def _variant_cache_key(species, chrom, pos, ref, alt):
    return (
        str(species).strip(),
        str(chrom).strip(),
        int(pos),
        str(ref).upper().strip(),
        str(alt).upper().strip(),
    )


def _variant_safe_name(key) -> str:
    raw = "_".join(str(p) for p in key)
    safe = "".join(c if c.isalnum() or c in "._-" else "_" for c in raw)
    return f"{safe[:48]}_{sha256(repr(key).encode()).hexdigest()[:16]}"


# ============================================================================
# SINGLE VARIANT PREDICTION
# ============================================================================
def predict_single_variant(
    species: str,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
):
    """
    Predict functional impact for a single variant.

    Returns:
        Tuple of (summary_md, interpretation_md, top_table_html,
                ranked_tracks=ranked,
                max_ranked_tracks=15,
                  bed_table_df, mlm_md, ranked_tracks)
    """
    _none9 = (None,) * 9

    try:
        # Validate inputs
        if not chrom or not ref or not alt:
            return (
                "❌ Error: Please provide all required fields (Chromosome, Position, Ref, Alt)",
                *_none9[1:],
            )

        if pos is None or pos <= 0:
            return (
                "❌ Error: Position must be a positive integer",
                *_none9[1:],
            )

        if _is_human_species(species):
            chrom = _inference._normalize_ucsc_chrom(chrom)  # '17' -> 'chr17', as MANE annotation needs
        ref_clean = ref.upper().strip()
        alt_clean = alt.upper().strip()

        if not _validate_allele(ref_clean):
            return (
                f"❌ Error: REF allele '{ref}' contains invalid characters. Use A/C/G/T/N only.",
                *_none9[1:],
            )
        if not _validate_allele(alt_clean):
            return (
                f"❌ Error: ALT allele '{alt}' contains invalid characters. Use A/C/G/T/N only.",
                *_none9[1:],
            )
        if ref_clean == alt_clean:
            return ("❌ Error: REF and ALT are the same, so there is no change to score.", *_none9[1:])

        cache_key = _variant_cache_key(species, chrom, pos, ref_clean, alt_clean)
        with _FULL_OUTPUT_LOCK:
            cached = _FULL_OUTPUT_CACHE.get(cache_key)
        if cached is not None:
            print(f"⚡ Full-output cache HIT: {species} {chrom}:{pos} {ref_clean}>{alt_clean}")
            return cached

        # Run inference (cached by exact variant tuple — examples and repeat
        # lookups return instantly)
        species = str(species).strip()
        print(f"🔬 Predicting {species} {chrom}:{pos} {ref_clean}>{alt_clean}...")
        try:
            results_df, ranked, profiles = _cached_inference(
                species, str(chrom), int(pos), ref_clean, alt_clean
            )
        except RuntimeError as fetch_err:
            if "REF mismatch" in str(fetch_err):
                return (
                    f"❌ **Reference allele does not match the genome.**\n\n{fetch_err}\n\n"
                    "Check the position (1-based, GRCh38 for human) and the REF allele.",
                    *_none9[1:],
                )
            assembly = "GRCh38" if _is_human_species(species) else "this species' current Ensembl assembly"
            hint = (
                f"Check that the chromosome name and position exist in {assembly}. "
                "If they do, the sequence service may be busy: try again in a moment."
            )
            return (
                f"❌ **Sequence retrieval failed.**\n\n{fetch_err}\n\n{hint}",
                *_none9[1:],
            )

        # Extract data
        row = results_df.iloc[0]

        gene = row.get("gene_name", "Unknown")
        region = row.get("region_class", "OTHER")
        if not _is_human_species(species):
            # Saved OMIA rows name their gene: "phenotype (GENE)".
            omia = row.get("omia_phenotype")
            gene = omia.rsplit("(", 1)[-1].rstrip(")") if isinstance(omia, str) and omia.endswith(")") else "not annotated"
            region = "not annotated"
        impact_bed = row.get("Impact_Score_BED", np.nan)
        impact_bw = row.get("Impact_Score_BW", np.nan)
        magi_score = row.get("Global_z_sum_log", np.nan)
        llr = row.get("LLR", np.nan)
        kl_mean = row.get("MLM_KL_mean", np.nan)
        indel_size = row.get("indel_size", 0)
        transcript_set = row.get("transcript_set", set())

        variant_type = "Indel" if indel_size else ("SNV" if len(ref_clean) == 1 else "MNV")
        length_note = ""
        if indel_size:
            remainder = int(row["indel_length_mod3"])
            length_note = f"  \n**Net length change:** {int(indel_size):+d} bp (mod 3 = {remainder})"
            if remainder and row.get("coding_sequence") == 1:
                length_note += ". Frameshift-length change with coding overlap."

        transcript_str = ""
        if transcript_set and len(transcript_set) > 0:
            transcript_ids = ", ".join(sorted(list(transcript_set))[:3])
            transcript_str = f"  \n**Transcripts:** `{transcript_ids}`"

        window_bp = int(row["analysis_window_bp"])
        context_start = max(1, pos - window_bp // 2)
        context_end = pos + window_bp // 2
        saved_note = ""
        if isinstance(row.get("clinvar_class"), str):
            saved_note += f"**ClinVar class (MAGI paper set):** {row['clinvar_class']}  \n"
        if isinstance(row.get("omia_phenotype"), str):
            saved_note += f"**OMIA:** {row['omia_phenotype']}  \n"
        if row.get("result_source") == "saved":
            coords = "" if _is_human_species(species) else f" · {row['assembly']} coordinates"
            saved_note += f"**Saved result**{coords} · no region track view  \n"

        # Inline genomic context tags (replaces separate Annotation Detail accordion)
        active_flags = [
            flag
            for flag in ANNOTATION_FLAGS
            if flag in row.index and row.get(flag, 0) == 1
        ]
        if not _is_human_species(species):
            context_tags = "not annotated (gene annotation is human only)"
        elif active_flags:
            context_tags = " · ".join(f"`{f}`" for f in active_flags)
        else:
            context_tags = "Intergenic (no annotated features)"

        # === 1. Unified ranking → fingerprint, table, region tracks ===
        top_table_df = build_top_track_table(
            ranked,
            max_rows=50,
            min_rows_by_type={"BED": 5},
        )

        fingerprint_fig = make_fingerprint_plot(ranked)

        interpretation_md = render_app_mechanism(row)

        species_name = _species_label(species)
        if _is_human_species(species):
            ucsc = _inference._normalize_ucsc_chrom(chrom)
            num = ucsc[3:]
            links = (
                f"[UCSC](https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position={ucsc}:{pos - 50}-{pos + 50})"
                f" · [gnomAD](https://gnomad.broadinstitute.org/variant/{num}-{pos}-{ref_clean}-{alt_clean}?dataset=gnomad_r4)"
            )
        elif row.get("result_source") == "saved":
            links = ""  # saved animal coordinates can be on an older assembly than Ensembl's site
        else:
            site = "plants.ensembl.org" if species in _inference.PLANT_SPECIES else "www.ensembl.org"
            links = (
                f"[Ensembl](https://{site}/{_inference.SPECIES_TO_ENSEMBL[species].capitalize()}/Location/View"
                f"?r={_inference._normalize_ensembl_chrom(chrom)}:{pos - 50}-{pos + 50})"
            )
        bigwig_value = (
            _fmt(impact_bw)
            if _is_human_species(species)
            else "N/A (human-only context tracks)"
        )
        summary_md = f"""
### Variant Summary

**Variant:** `{chrom}:{pos} {ref_clean}>{alt_clean}` ({variant_type})  
**Species:** {species_name} (`{species}`)  
**Gene:** {gene if gene else "Intergenic"}  
**Region:** {region}{transcript_str}  
**Genomic context:** {context_tags}{length_note}  
{f'**View in:** {links}  ' if links else ''}
{saved_note}
{_top_signals_md(row, ranked, species)}

| Metric | Value |
|--------|-------|
| MAGI score{"" if _is_human_species(species) else " (human baseline, BED tracks only)"} | {_fmt(magi_score)} |
| BED Impact Score | {_fmt(impact_bed)} |
| BigWig Impact Score | {bigwig_value} |

**Analysis window:** `{chrom}:{context_start:,}-{context_end:,}` ({context_end - context_start:,} bp)  
"""

        # === 2. BED Table (all 21 elements) ===
        bed_table = []
        for name in _MODEL_CACHE.get("bed_names", []):
            ref_col = f"REF_BED_{name}"
            delta_col = f"D_BED_{name}"
            if ref_col in row.index and delta_col in row.index:
                ref_val = row[ref_col]
                delta_val = row[delta_col]
                alt_val = (
                    ref_val + delta_val
                    if not pd.isna(ref_val) and not pd.isna(delta_val)
                    else np.nan
                )
                bed_table.append(
                    {
                        "Element": name,
                        "REF": f"{ref_val:.4f}" if not pd.isna(ref_val) else "N/A",
                        "ALT": f"{alt_val:.4f}" if not pd.isna(alt_val) else "N/A",
                        "Delta": f"{delta_val:+.5f}"
                        if not pd.isna(delta_val)
                        else "N/A",
                    }
                )
        bed_table_df = pd.DataFrame(bed_table)

        # === 3. Sequence model metrics ===
        kl_max = row.get("MLM_KL_max", np.nan)
        logprob_ref = row.get("MLM_logprob_ref", np.nan)
        logprob_alt = row.get("MLM_logprob_alt", np.nan)
        ref_5mer = row.get("REF_5mer", "N/A") or "N/A"
        alt_5mer = row.get("ALT_5mer", "N/A") or "N/A"

        mlm_md = f"""
How the NT model's predictions at the variant change from REF to ALT:

- **LLR (Log-Likelihood Ratio):** {_fmt(llr)}{" *(SNVs only)*" if pd.isna(llr) else ""}
- **KL Divergence (mean):** {_fmt(kl_mean)}  
  Average KL(ALT \u2225 REF) across the evaluated span  
- **KL Divergence (max):** {_fmt(kl_max)}  
- **Log-prob REF:** {_fmt(logprob_ref, fmt=".4f")}  
- **Log-prob ALT:** {_fmt(logprob_alt, fmt=".4f")}  
- **Context (REF):** `{ref_5mer}`  
- **Context (ALT):** `{alt_5mer}`  
"""

        if abs(indel_size) > 0 and pd.notna(row.get("EMB_l2_dist", np.nan)):
            emb_cosine = row.get("EMB_cosine_dist", np.nan)
            emb_l2 = row.get("EMB_l2_dist", np.nan)
            emb_max = row.get("EMB_max_pos_dist", np.nan)
            emb_mean = row.get("EMB_mean_pos_dist", np.nan)
            mlm_md += f"""
**Embedding Distance Metrics (Indel-specific):**
- Cosine Distance: {_fmt(emb_cosine)}
- L2 Distance: {_fmt(emb_l2)}
- Max per-position dist: {_fmt(emb_max)}
- Mean per-position dist: {_fmt(emb_mean)}
"""

        # === 4. CSV Export (per-variant filename so cached paths remain valid) ===
        try:
            csv_name = f"cache_{_variant_safe_name(cache_key)}_result.csv"
            result_csv_path = str(OUTPUT_DIR / csv_name)
            results_df.to_csv(result_csv_path, index=False)
        except Exception as e:
            print(f"⚠️  CSV export failed: {e}")
            result_csv_path = None

        # === 5. Region Tracks Plot (uses unified ranking) ===
        try:
            region_tracks_fig = generate_region_tracks_plot(
                ranked_tracks=ranked,
                max_ranked_tracks=10,
                visible_radius_bp=TRACK_VIEW_RADIUS_BP,
                profiles=profiles,
            )
        except Exception as e:
            print(f"⚠️  Region tracks plot failed: {e}")
            region_tracks_fig = None

        result = (
            summary_md,
            interpretation_md,
            _html_table(top_table_df),
            fingerprint_fig,
            region_tracks_fig,
            result_csv_path,
            bed_table_df,
            mlm_md,
            {"ranked": ranked, "profiles": profiles},  # for track-filter re-renders
        )

        with _FULL_OUTPUT_LOCK:
            if len(_FULL_OUTPUT_CACHE) >= _FULL_OUTPUT_MAX:
                _FULL_OUTPUT_CACHE.pop(next(iter(_FULL_OUTPUT_CACHE)))  # oldest first
            _FULL_OUTPUT_CACHE[cache_key] = result

        return result

    except Exception as e:
        import traceback

        error_msg = f"❌ **Error during prediction:**\n\n```\n{str(e)}\n```\n\n**Traceback:**\n```\n{traceback.format_exc()}\n```"
        return (error_msg, None, None, None, None, None, None, None, None)


# ============================================================================
# BATCH PREDICTION
# ============================================================================
BATCH_LIMIT = 10  # variants that need the model
SAVED_BATCH_LIMIT = 1000  # lines per run, saved results included
_BATCH_RESULTS: dict = {}  # (species, input hash) -> summary table, for repeated batches


def predict_batch_wrapper(species, file, text, progress=gr.Progress()):
    """Wrapper with ZeroGPU decorator if available."""
    return predict_batch(species, file, text, progress)


# Apply batch decorator if available
if HAS_SPACES and spaces is not None:
    predict_batch_wrapper = spaces.GPU(predict_batch_wrapper)


def predict_batch(species, file, text=None, progress=gr.Progress()):
    """Score up to BATCH_LIMIT variants; return a preview table and the summary and full CSVs."""
    try:
        input_df = read_variants(file, text)
        if len(input_df) > SAVED_BATCH_LIMIT:
            raise ValueError(f"Batch size limited to {SAVED_BATCH_LIMIT} lines (received {len(input_df)})")

        input_df["chrom"] = input_df["chrom"].str.strip()
        input_df["pos"] = pd.to_numeric(input_df["pos"], errors="coerce")
        for col in ("ref", "alt"):
            input_df[col] = input_df[col].fillna("").str.strip().str.upper()
        bad = ~(
            input_df["ref"].map(_validate_allele)
            & input_df["alt"].map(_validate_allele)
            & (input_df["pos"] > 0)
            & (input_df["pos"] % 1 == 0)
            & (input_df["ref"] != input_df["alt"])
        )
        if bad.any():
            rows = ", ".join(str(i + 1) for i in input_df.index[bad])
            raise ValueError(
                f"Invalid row(s) {rows}: use a positive whole-number position, "
                "A/C/G/T/N alleles, and an ALT different from REF"
            )
        input_df["pos"] = input_df["pos"].astype(int)

        species = str(species).strip()
        if _is_human_species(species):
            input_df["chrom"] = input_df["chrom"].map(_inference._normalize_ucsc_chrom)
        stamp = sha256(input_df.to_csv().encode()).hexdigest()[:12]
        summary_path = OUTPUT_DIR / f"magi_batch_{species}_{stamp}_summary.csv"
        full_path = OUTPUT_DIR / f"magi_batch_{species}_{stamp}_all_tracks.csv"
        downloads = [str(summary_path), str(full_path)]
        if (species, stamp) in _BATCH_RESULTS and full_path.exists():  # same batch already scored
            return _BATCH_RESULTS[species, stamp], downloads

        print(f"🔬 Processing batch of {len(input_df)} variants for {species}...")
        variants = input_df[["chrom", "pos", "ref", "alt"]]
        records = variants.to_dict("records")
        keys = [_lookup_key(species, **v) for v in records]
        rows, new = {}, {}  # one entry per distinct variant, so a repeated line runs once
        for key, variant in zip(keys, records):
            if key in rows or key in new:
                continue
            stored = _saved_row(species, **variant) or _SCORED.get(key)
            if stored is None:
                new[key] = variant
            else:
                rows[key] = stored
        if len(new) > BATCH_LIMIT:
            raise ValueError(
                f"{len(new)} variants need the model; the limit is {BATCH_LIMIT} per run "
                "(saved, example and recently scored variants don't count)."
            )
        for key, variant in progress.tqdm(new.items(), desc="Scoring new variants"):
            live = predict_variants(pd.DataFrame([variant]), device=DEVICE, species=species, cache_profiles=False)
            rows[key] = live.iloc[0].to_dict()
            _remember(species, rows[key])
        # One frame from all rows (concatenating one-row frames is slow), spelled as in this batch.
        results_df = pd.DataFrame([rows[key] for key in keys]).assign(
            **{column: variants[column].to_numpy() for column in variants}
        )
        results_df = _prepare_results(results_df, species)
        preview_df = format_summary_table(results_df)
        if "Mechanism" in preview_df:
            preview_df["Mechanism"] = preview_df["Mechanism"].map(lambda m: _mechanism_label(m) if isinstance(m, str) and m else m)
        results_df.to_csv(full_path, index=False)
        preview_df.to_csv(summary_path, index=False)
        errors = results_df.get("fetch_error", pd.Series("", index=results_df.index)).fillna("")
        if not (errors.ne("") & ~errors.str.startswith("REF mismatch")).any():  # keep retrying failed fetches
            _BATCH_RESULTS[species, stamp] = preview_df
        print(f"✅ Batch processing complete: {len(results_df)} variants")
        return preview_df, downloads

    except ValueError as e:  # bad input: the message is for the user
        return pd.DataFrame([{"Error": str(e)}]), None
    except Exception as e:
        import traceback

        traceback.print_exc()
        return pd.DataFrame([{"Error": str(e)}]), None


CITATION_MD = """
Dan Ofer, Stav Zok, Michal Linial. MAGI: Mechanistic Consequences of Genetic Variants via Genomic
Foundation Models. *bioRxiv* 2026.05.31.729117; doi: [10.64898/2026.05.31.729117](https://doi.org/10.64898/2026.05.31.729117)

```bibtex
@article{ofer2026magi,
  title   = {MAGI: Mechanistic Consequences of Genetic Variants via Genomic Foundation Models},
  author  = {Ofer, Dan and Zok, Stav and Linial, Michal},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.05.31.729117},
  url     = {https://www.biorxiv.org/content/10.64898/2026.05.31.729117v1}
}
```

Please also cite the NTv3 model ([InstaDeepAI on Hugging Face](https://huggingface.co/InstaDeepAI)).
"""


# ============================================================================
# GRADIO INTERFACE
# ============================================================================
def build_interface():
    """Build the Gradio interface."""

    supported = _MODEL_CACHE.get("species_to_token_id") or SUPPORTED_UI_SPECIES
    _species_choices = [
        (f"{label} ({species})", species)
        for species, label in SUPPORTED_UI_SPECIES.items()
        if species in supported
    ]

    if _APP_READY:
        _status_line = "🟢 **Model ready**"
    else:
        _status_line = "🔴 **Model failed to load** — Check configuration and logs"

    app = gr.Blocks(title="MAGI Variant Interpreter")

    with app:
        gr.Markdown(
            """
        # 🧬 MAGI Variant Interpreter

        MAGI scores how a DNA variant changes the NTv3 model's predictions of genomic elements (coding sequence, splice sites, UTRs, promoters, enhancers, CTCF sites) and, for human, of thousands of assay tracks (histone marks, chromatin accessibility, CAGE). It ranks the largest changes and names a likely mechanism with fixed rules.

        Human variants (GRCh38) also get gene annotation and assay tracks. 14 other animals and 6 plants are scored on their current Ensembl assembly.

        MAGI was developed by Dan Ofer, Stav Zok and Michal Linial.
        """,
            elem_classes="variant-header",
        )
        gr.Markdown(_status_line)

        with gr.Tabs():
            # ===================================================================
            # TAB 1: SINGLE VARIANT
            # ===================================================================
            with gr.Tab("Single variant"):
                gr.Markdown("""
                Enter one variant. Human positions are GRCh38/hg38; other species use their current Ensembl assembly.
                """)

                with gr.Row():
                    with gr.Column(scale=1):
                        species_input = gr.Dropdown(
                            choices=_species_choices,
                            label="Species",
                            value="human",
                            filterable=False,  # a pick list: a searchable box can be typed in and emptied
                        )
                        chrom_input = gr.Dropdown(
                            choices=CHROMOSOME_CHOICES["human"],
                            label="Chromosome",
                            value=EXAMPLE_VARIANTS[0][1],
                            filterable=True,
                            allow_custom_value=True,
                        )
                        pos_input = gr.Number(
                            label="Position (1-based)",
                            value=EXAMPLE_VARIANTS[0][2],
                            precision=0,
                        )
                    with gr.Column(scale=1):
                        ref_input = gr.Textbox(
                            label="Reference Allele",
                            value=EXAMPLE_VARIANTS[0][3],
                            max_lines=1,
                        )
                        alt_input = gr.Textbox(
                            label="Alternate Allele",
                            value=EXAMPLE_VARIANTS[0][4],
                            max_lines=1,
                        )

                predict_btn = gr.Button(
                    "Score variant", variant="primary", size="lg"
                )

                examples = gr.Examples(
                    examples=[list(v) for _, v in UI_EXAMPLES],
                    example_labels=[label for label, _ in UI_EXAMPLES],
                    inputs=[
                        species_input,
                        chrom_input,
                        pos_input,
                        ref_input,
                        alt_input,
                    ],
                    label="Examples",
                    examples_per_page=len(UI_EXAMPLES),
                )

                gr.Markdown("---")
                gr.Markdown("### Results", elem_id="results")

                with gr.Row():
                    with gr.Column(scale=1):
                        summary_output = gr.Markdown()
                    with gr.Column(scale=1):
                        interpretation_output = gr.Markdown()

                ranked_state = gr.State(value=None)

                with gr.Accordion("Region track view", open=True) as region_box:
                    gr.Markdown(
                        "*REF (dashed) and ALT (solid) for the top tracks. Red shading: ALT higher; "
                        "blue: ALT lower. Drag to zoom; double-click to reset, and again to show ±1 kb. Hover for values; "
                        "the camera icon saves a PNG.*"
                    )
                    track_filter_dd = gr.Dropdown(
                        choices=["All", "BED", "BigWig"],
                        value="All",
                        label="Track type",
                    )
                    region_tracks_output = gr.Plot(show_label=False)

                fingerprint_output = gr.Plot(show_label=False)
                gr.Markdown("**Top ranked tracks** (BED + BigWig, ordered by |Δ|)")
                top_table_output = gr.HTML()

                with gr.Accordion("Download", open=False):
                    download_single_output = gr.File(label="Download CSV")

                with gr.Accordion("All BED elements", open=False):
                    bed_table_output = gr.DataFrame(
                        wrap=True,
                    )

                with gr.Accordion("Sequence-model metrics", open=False):
                    mlm_output = gr.Markdown()

                # One handler per route: a picked species resets the chromosome; an example keeps its own.
                species_input.input(
                    _pick_species, inputs=species_input, outputs=chrom_input, queue=False
                )
                examples.load_input_event.then(
                    lambda species: gr.update(choices=_chromosome_choices(species)),
                    inputs=species_input,
                    outputs=chrom_input,
                    queue=False,
                )
                # Connect button
                single_io = dict(
                    fn=predict_single_variant_wrapper,
                    inputs=[species_input, chrom_input, pos_input, ref_input, alt_input],
                    outputs=[
                        summary_output,
                        interpretation_output,
                        top_table_output,
                        fingerprint_output,
                        region_tracks_output,
                        download_single_output,
                        bed_table_output,
                        mlm_output,
                        track_filter_dd,
                        ranked_state,
                        region_box,
                    ],
                )
                predict_btn.click(**single_io, concurrency_id="inference", concurrency_limit=1)
                # Stored examples skip the model, so they don't wait behind a running prediction.
                examples.load_input_event.then(**single_io, concurrency_limit=4)
                # The results sit below the fold, so a click would seem to do nothing.
                examples.load_input_event.then(
                    None, js="() => { document.getElementById('results').scrollIntoView({behavior: 'smooth'}) }"
                )
                app.load(**single_io, concurrency_limit=4)  # show the default example on page load

                track_filter_dd.input(  # .input: the reset after each prediction does not re-render
                    fn=_update_region_filter,
                    inputs=[ranked_state, track_filter_dd],
                    outputs=region_tracks_output,
                )

            # ===================================================================
            # TAB 2: BATCH UPLOAD
            # ===================================================================
            with gr.Tab("Batch"):
                gr.Markdown(f"""
                ### Batch variants
                Paste variants or upload a file. Each line gives chromosome, 1-based position, REF and ALT,
                separated by commas, tabs or spaces. A header row is optional, and VCF files work as they are.
                An uploaded file is used instead of the pasted text.

                Up to {BATCH_LIMIT} new variants per run; stored ones (examples, ClinVar, OMIA, recently scored)
                load instantly, up to {SAVED_BATCH_LIMIT} lines.
                """)

                with gr.Row():
                    batch_text_input = gr.Textbox(
                        label="Paste variants",
                        value="\n".join(f"{c},{p},{r},{a}" for _, c, p, r, a in EXAMPLE_VARIANTS),
                        lines=6,
                    )
                    file_input = gr.File(
                        label="Or upload a CSV, TSV or VCF file",
                        file_types=[".csv", ".tsv", ".txt", ".vcf"],
                    )

                batch_species_input = gr.Dropdown(
                    choices=_species_choices,
                    label="Species",
                    value="human",
                    filterable=False,
                )

                batch_btn = gr.Button("Score batch", variant="primary", size="lg")

                preview_output = gr.DataFrame(label="Summary", wrap=True)
                download_output = gr.File(
                    label="Downloads: summary CSV, and full CSV with track-level results",
                    file_count="multiple",
                )

                batch_btn.click(
                    fn=predict_batch_wrapper,
                    concurrency_id="inference",
                    concurrency_limit=1,
                    inputs=[batch_species_input, file_input, batch_text_input],
                    outputs=[preview_output, download_output],
                )

            # ===================================================================
            # TAB 3: DOCUMENTATION
            # ===================================================================
            with gr.Tab("Documentation"):
                gr.Markdown("""
                ## About MAGI

                MAGI scores a variant by comparing NTv3's predictions for the reference and alternate sequence. It reports:
                - changes in 21 genomic elements (BED tracks: exons, introns, splice sites, UTRs, promoters, enhancers, CTCF sites and others) and, for human, in 3,602 assay tracks (BigWig: histone marks, chromatin accessibility, CAGE, RNA-seq)
                - sequence-model metrics: LLR (SNVs), KL divergence, log-probability change, and embedding distances (indels)
                - gene and region annotation from MANE Select transcripts (human)
                - a MAGI score and a rule-based mechanism call

                ### Scores
                - **MAGI score** (`Global_z_sum_log`): the size of the predicted molecular change across all tracks, Σ log(1 + |z|) against a baseline of benign variants. Non-human species use the human baseline and BED tracks only, so compare their scores within a species.
                - **BED impact**: mean |Δ| of the 3 largest BED changes. **BigWig impact**: mean |Δ| of the 10 largest BigWig changes.
                - Δ is ALT − REF in the NT track score (0–1): positive means higher with the alternate allele.

                ### Mechanism
                MAGI's rules (rule set v2) name the first matching mechanism, the signal that triggered it, and whether the variant sits inside the predicted ORF. Frameshifts are called from the alleles; ClinVar frameshifts also get their NMD prediction. Human variants can get RNA-coverage tags, such as RNA loss in one tissue. The full CSV lists all matches (`NT_All_Mechanisms`) and the call of the v1 rules (`NT_v1_Mechanism`).

                ### Saved results
                The examples, the MAGI paper's 54,040 ClinVar variants, and 589 OMIA variants in dog (CanFam3.1 coordinates), cat and chicken (GRCg6a coordinates) return saved results at once. Other variants run the model, about 40 seconds each on this server.

                ### Inputs
                - Human positions are GRCh38/hg38; other species use their current Ensembl assembly, with sequence fetched from Ensembl.
                - Model: `InstaDeepAI/NTv3_650M_post`, 16 kb window.
                - Each variant is scored on its own, without phasing.
""")

        gr.Markdown(
            "---\n**MAGI** · [Paper (bioRxiv)](https://www.biorxiv.org/content/10.64898/2026.05.31.729117v1)"
            " · [Code (GitHub)](https://github.com/ddofer/magi)"
            " · Model: [NTv3](https://huggingface.co/InstaDeepAI/NTv3_650M_post) by InstaDeepAI"
        )
        with gr.Accordion("Cite MAGI", open=False):
            gr.Markdown(CITATION_MD)

    return app


# Build app at module level for Gradio/Spaces auto-detection
app = build_interface()

if __name__ == "__main__":
    # Fetch the chromosome lists ahead: a slow Ensembl reply can otherwise overwrite a later choice.
    threading.Thread(target=lambda: list(map(_chromosome_choices, SUPPORTED_UI_SPECIES)), daemon=True).start()
    # Gradio 6: theme and css are launch() arguments; set on Blocks they are overwritten.
    # SSR mode logged API-info errors and 429 heartbeats on the Space.
    app.launch(theme=gr.themes.Soft(), css=CUSTOM_CSS, ssr_mode=False)
