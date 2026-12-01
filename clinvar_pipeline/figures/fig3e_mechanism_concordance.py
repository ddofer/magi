"""Fig 3e — concordance by NT-assigned mechanism (signal_mechanism_concordance_fig.ipynb)."""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

PIPELINE_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PIPELINE_ROOT))
sys.path.insert(0, str(PIPELINE_ROOT / "vendor"))

from config import PATHS
from figures.common import ensure_dirs
from figures.merge_eval import _read_llm_results
from figures.plotting import plot_concordance_by_mechanism
from nt_mechanism_assignment import run_assignment


def _attach_mechanisms(llm_df: pd.DataFrame, mech_csv: str) -> pd.DataFrame:
    mech = pd.read_csv(mech_csv, usecols=lambda c: c in {"#VariationID", "NT_Mechanism"})
    lookup = mech.set_index("#VariationID")["NT_Mechanism"]
    out = llm_df.copy()
    out["NT_Mechanism"] = out["#VariationID"].map(lookup).fillna("UNCERTAIN_SIGNIFICANCE")
    return out


def run(*, assign: bool = False, ruleset: str = "v1") -> None:
    """Rule set v1 writes fig3e.png (as published); v2 writes fig3e_v2.png."""
    ensure_dirs()
    sfx = "" if ruleset == "v1" else f"_{ruleset}"
    snp_csv, indel_csv = PATHS[f"snp_mechanisms_csv{sfx}"], PATHS[f"indel_mechanisms_csv{sfx}"]
    fig_snp, fig_indel = PATHS[f"fig3e{sfx}"], PATHS[f"fig3e_indel{sfx}"]
    if assign or not Path(snp_csv).exists():
        run_assignment(PATHS["snp_annotated_signaled"], snp_csv, "snp", ruleset=ruleset)
        run_assignment(PATHS["indel_annotated_signaled"], indel_csv, "indel", ruleset=ruleset)

    snp_res = _attach_mechanisms(_read_llm_results("snp"), snp_csv)
    indel_res = _attach_mechanisms(_read_llm_results("indel"), indel_csv)

    plot_concordance_by_mechanism(snp_res, "snp", Path(fig_snp), Path(fig_snp).with_suffix(""), min_samples=20)
    plot_concordance_by_mechanism(indel_res, "indel", Path(fig_indel), Path(fig_indel).with_suffix(""), min_samples=20)
    print(f"  Fig3e ({ruleset}) → {fig_snp} (+ indel: {fig_indel})")
