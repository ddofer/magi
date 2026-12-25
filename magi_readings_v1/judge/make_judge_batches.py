"""Build Opus judge batches for the paper's rationale cohort, with the paper's own judge prompts (clinvar_pipeline/clinvar/prompts.py).
25 variants per batch, sorted by ClinVar ID. Each variant block is the paper's user prompt, unchanged."""
import sys, os, pandas as pd, numpy as np
REPO = "/opt/hpc/ddofer/magi-rebuttal/"; R = "/storage/users/ddofer/magi_readings_v1/judge/"
sys.path.insert(0, REPO + "clinvar_pipeline")
from clinvar.prompts import make_variant_prompt, get_system_prompt
N = 25
for kind, name in (("snp", "snps"), ("indel", "indels")):
    d = pd.read_parquet(REPO + f"data/stav_data/stav data/annotated_{name}_signaled.parquet")
    ev = pd.read_csv(REPO + f"analyses/LLM Judgement results/{kind}_evaluation_results_v2.csv", usecols=["#VariationID", "concordance"])
    d = d[d["#VariationID"].isin(ev["#VariationID"])].drop_duplicates("#VariationID").sort_values("#VariationID")
    d.index = d["#VariationID"].astype(int)   # the paper's prompt prints the row label as the variant id
    print(kind, "judged by Gemini:", len(ev), "| found with signals:", len(d))
    out = R + f"batches_{kind}/"; os.makedirs(out, exist_ok=True)
    if any(f.endswith(".out.jsonl") for f in os.listdir(out)): sys.exit(out + " already has judge output; not rebuilding")
    open(R + f"system_prompt_{kind}.txt", "w").write(get_system_prompt(kind))
    for b, i in enumerate(range(0, len(d), N)):
        s = d.iloc[i:i + N]
        open(out + f"{kind[0]}{b:04d}.in.txt", "w").write("\n\n".join(make_variant_prompt(r, kind) for _, r in s.iterrows()) + "\n")
    print("  batches:", b + 1); print(open(out + f"{kind[0]}0000.in.txt").read()[:1500])
