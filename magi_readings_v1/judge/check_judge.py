"""Check judge output and compare with the paper's Gemini verdicts. Usage: check_judge.py  -> judge/status.csv, out/verdicts.parquet"""
import os, re, json, glob, pandas as pd
from sklearn.metrics import cohen_kappa_score
REPO = "/opt/hpc/ddofer/magi-rebuttal/"; R = "/storage/users/ddofer/magi_readings_v1/"
C = {"CONCORDANT", "PARTIAL", "DISCORDANT", "NOT_APPLICABLE"}; rows, st = [], []
for kind in ("snp", "indel"):
    for f in sorted(glob.glob(R + f"judge/batches_{kind}/*.in.txt")):
        b = os.path.basename(f)[:-7]; ids = re.findall(r"^## Variant: (\S+)", open(f).read(), re.M); fo = f[:-7] + ".out.jsonl"; s = "missing"
        if os.path.exists(fo):
            try:
                o = [json.loads(l) for l in open(fo).read().splitlines() if l.strip()]
                s = "ok" if [str(x.get("id")) for x in o] == ids and all(x.get("concordance") in C for x in o) else "check"
            except Exception: s = "bad_json"
            if s == "ok": rows += [dict(kind=kind, batch=b, **{k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in x.items()}) for x in o]
        st.append(dict(kind=kind, batch=b, n=len(ids), status=s))
S = pd.DataFrame(st); S.to_csv(R + "judge/status.csv", index=False); print(S.groupby(["kind", "status"]).size().unstack(fill_value=0).to_string())
if rows:
    d = pd.DataFrame(rows); d["id"] = d["id"].astype(str)
    g = pd.concat([pd.read_csv(REPO + f"analyses/LLM Judgement results/{k}_evaluation_results_v2.csv", usecols=["#VariationID", "concordance"]).assign(kind=k) for k in ("snp", "indel")])
    g["id"] = g["#VariationID"].astype(str); d = d.merge(g[["kind", "id", "concordance"]].rename(columns={"concordance": "gemini"}), on=["kind", "id"], how="left"); d["gemini"] = d.gemini.fillna("no_verdict")
    for k, s in d.groupby("kind"):
        print(f"\n{k}: {len(s)} judged | same verdict as Gemini {(s.concordance == s.gemini).mean():.3f} | kappa {cohen_kappa_score(s.concordance, s.gemini):.2f}")
        print(pd.crosstab(s.gemini, s.concordance).to_string())
    os.makedirs(R + "out", exist_ok=True); d = d.rename(columns={"concordance": "opus"})
    for c in d.columns[d.dtypes == object]: d[c] = d[c].map(lambda v: None if v is None or (isinstance(v, float) and pd.isna(v)) else str(v))   # judges sometimes write a bare true/false
    d.to_parquet(R + "out/verdicts.parquet", index=False)
