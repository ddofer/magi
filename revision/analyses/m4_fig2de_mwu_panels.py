"""Regenerate Fig 2d/e (NTv3-650M, 64 kb) with the same artwork as paper_figures/regen_fig2_de_panels.py,
but panel-e significance from two-sided Mann-Whitney U (Bonferroni over 21), matching the revised legend."""
import sys, numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "paper_figures"))
import regen_fig2_de_panels as R
_orig = R.compute_per_element_stats
def mwu_stats(df):
    res, bonf = _orig(df)
    P, B = df[df.label == "Pathogenic"], df[df.label == "Benign"]
    u = {e: stats.mannwhitneyu(P[f"D_BED_{e}"].abs(), B[f"D_BED_{e}"].abs(), alternative="two-sided") for e in res.Element}
    res["Welch_P_Value"] = res["P_Value"]
    res["P_Value"] = [u[e].pvalue for e in res.Element]
    res["Rank_biserial_r"] = [2 * u[e].statistic / (len(P) * len(B)) - 1 for e in res.Element]
    res["Significant"] = res["P_Value"] < bonf
    return res, bonf
R.compute_per_element_stats = mwu_stats
sys.argv = [sys.argv[0], "--outdir", str(ROOT / "revision/figs/fig2de_mwu")]
R.main()
