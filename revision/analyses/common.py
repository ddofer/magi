"""Shared loaders for reviewer-response analyses. Read-only w.r.t. repo data."""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "revision" / "analyses" / "out"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "analyses"))

SNP_DELTAS = ROOT / "clinvar_new_deltas.parquet"          # NTv3-650M, 64 kb, 40,976 SNVs
INDEL_DELTAS = ROOT / "clinvar_indel_deltas.parquet"      # 13,064 indels
SNP_ANNOT = ROOT / "data/stav_data/stav data/annotated_snps_signaled.parquet"   # 9,786 judged SNVs
INDEL_ANNOT = ROOT / "data/stav_data/stav data/annotated_indels_signaled.parquet"  # 12,301 judged indels
JUDGE_SNP = ROOT / "analyses/LLM Judgement results/snp_evaluation_results_v2.csv"
JUDGE_INDEL = ROOT / "analyses/LLM Judgement results/indel_evaluation_results_v2.csv"
AF_SNP = ROOT / "data/stav_data/stav data/AFs/snps_AF_sub.csv"
AF_INDEL = ROOT / "data/stav_data/stav data/AFs/indel_AF_sub.csv"
VARIANT_SUMMARY = ROOT / "LLM pipeline inputs/LLM pipeline inputs/variant_summary.txt.gz"
CONFIG = ROOT / "config.json"
TRACK_META = ROOT / "functional_tracks_metadata_human.csv"
BASELINES = ["CADD", "GPN-MSA", "phyloP-100v", "phyloP-241m", "phastCons-100v", "ESM-1b", "NT", "HyenaDNA"]


def harmonize_label(s: pd.Series) -> pd.Series:
    if s.dtype == bool:
        return s.map({True: "Pathogenic", False: "Benign"})
    if s.dtype != object:
        return s.map({1: "Pathogenic", 0: "Benign"})
    return s


def load_deltas(path, extra=()):
    pf = pq.ParquetFile(str(path))
    names = pf.schema.names
    bed = sorted(c for c in names if c.startswith("D_BED_")); bw = sorted(c for c in names if c.startswith("D_BW_"))
    meta = [c for c in ["chrom", "pos", "ref", "alt", "label", "variant_type", "variant_id", "#VariationID",
                        "indel_size", "LLR", "MLM_Prior", *extra] if c in names]
    df = pf.read(columns=meta + bed + bw).to_pandas()
    df["label"] = harmonize_label(df["label"])
    if "variant_type" not in df.columns:
        df["variant_type"] = "snp"
    return df, bed, bw


def load_variant_summary_grch38(cols=("VariationID", "Type", "Chromosome", "PositionVCF", "ReferenceAlleleVCF",
                                      "AlternateAlleleVCF", "GeneSymbol", "ReviewStatus", "LastEvaluated",
                                      "ClinicalSignificance", "NumberSubmitters")):
    """GRCh38 rows only. ~2 min. Cached to parquet in OUT."""
    cache = OUT / "_variant_summary_grch38.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    chunks = []
    for ch in pd.read_csv(VARIANT_SUMMARY, sep="\t", usecols=list(cols) + ["Assembly"], chunksize=500_000,
                          low_memory=False, dtype=str):
        ch = ch[ch["Assembly"] == "GRCh38"].drop(columns="Assembly")
        chunks.append(ch)
    vs = pd.concat(chunks, ignore_index=True)
    vs["LastEvaluated"] = pd.to_datetime(vs["LastEvaluated"], errors="coerce", format="%b %d, %Y")
    vs["VariationID"] = vs["VariationID"].astype(int)
    vs.to_parquet(cache)
    return vs


def z_sum_log(matrix: np.ndarray, mu: np.ndarray, sigma: np.ndarray) -> np.ndarray:
    sigma = sigma.copy(); sigma[~np.isfinite(sigma) | (sigma < 1e-8)] = 1.0
    z = (matrix - mu) / sigma
    z = np.nan_to_num(z, nan=0.0)
    return np.log1p(np.abs(z)).sum(axis=1)


def score_benign_per_type(df, cols):
    """Published impact score: z against benign rows of the same variant_type, then sum log(1+|z|)."""
    M = df[cols].values.astype(np.float64); ben = (df.label == "Benign").values; s = np.full(len(df), np.nan)
    for t in df.variant_type.unique():
        idx = (df.variant_type == t).values; fm = idx & ben
        if fm.sum() < 10: fm = ben
        mu, sg = fit_bg(M, fm); s[idx] = z_sum_log(M[idx], mu, sg)
    return s


def fit_bg(matrix, mask, robust=False):
    sub = matrix[mask]
    if robust:
        mu = np.nanmedian(sub, axis=0)
        sigma = 1.4826 * np.nanmedian(np.abs(sub - mu), axis=0)
    else:
        mu = np.nanmean(sub, axis=0); sigma = np.nanstd(sub, axis=0)
    return mu, sigma


def auc_ci(y, s, n_boot=300, seed=0):
    from sklearn.metrics import roc_auc_score
    y = np.asarray(y); s = np.asarray(s)
    ok = np.isfinite(s)
    y, s = y[ok], s[ok]
    a = roc_auc_score(y, s)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max():
            continue
        boots.append(roc_auc_score(y[i], s[i]))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return a, lo, hi, int(ok.sum())


def cohens_d(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / sp
