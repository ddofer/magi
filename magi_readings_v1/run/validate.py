"""Check reader output. Usage: validate.py <dir> [batch ...]  (no batch names: every *.in.txt in dir). Writes <dir>/status.csv."""
import sys, os, re, json, glob, pandas as pd
E = dict(mechanism={"splicing","start_or_stop","reading_frame","regulatory","utr_or_polyA","none_seen"}, strength={"none","weak","moderate","strong"},
         rule_check={"agree","partly","disagree","signal_without_rule","rule_without_signal","no_rule_no_signal"},
         test={"rna_assay","minigene","reporter_assay","protein_assay","none"},
         unusual_type={"","label_conflict","assay_conflict","gained_element","rule_mismatch","rare_pattern"}, unsure_type={"","conflicting_signals","transcript_context","outside_model_view"})
NUM = re.compile(r"(?<![\w.])([-+]?)(\d+\.\d+)")
def check(d, b):
    fi, fo = f"{d}/{b}.in.txt", f"{d}/{b}.out.jsonl"
    ins = {re.match(r"id=(\S+)", l).group(1): l for l in open(fi).read().splitlines() if l.startswith("id=")}
    nh = sum(l.startswith("#") for l in open(fi).read().splitlines())
    st = dict(batch=b, n=len(ins), status="missing", rows=0, genes=0, bad_enum=0, bad_num=0, long=0)
    if not os.path.exists(fo): return st, []
    rows, genes = [], []
    for l in open(fo).read().splitlines():
        if not l.strip(): continue
        try: o = json.loads(l)
        except Exception: st["status"] = "bad_json"; return st, []
        (rows if "id" in o else genes).append(o)
    st.update(rows=len(rows), genes=len(genes))
    if [o["id"] for o in rows] != list(ins): st["status"] = "id_mismatch"; return st, rows
    for o in rows:
        for k in ("unusual_type", "unusual", "unsure_type", "unsure"): o.setdefault(k, "")
        bad = [k for k, v in E.items() if str(o.get(k)) not in v] + ([] if o.get("damage") in (1, 2, 3, 4, 5) else ["damage"]) + ([] if str(o.get("reading", "")).strip() else ["reading"])
        o["_bad_enum"] = ",".join(bad); src = ins[o["id"]]; srcnum = {s + n for s, n in NUM.findall(src)}; wrong = []
        for s, n in NUM.findall(" ".join(str(o.get(k, "")) for k in ("reading", "unusual", "unsure"))):
            ok = (s + n in srcnum) if s else (n in ("0.05", "0.10", "0.15", "0.20") or any(x + n in srcnum for x in ("", "+", "-")))   # a signed value must match with its sign; an unsigned one may restate any input value or a threshold named in the prompt
            if not ok: wrong.append(s + n)
        o["_bad_num"] = ",".join(wrong); o["_words"] = len(str(o.get("reading", "")).split())
    st.update(bad_enum=sum(bool(o["_bad_enum"]) for o in rows), bad_num=sum(bool(o["_bad_num"]) for o in rows), long=sum(o["_words"] > 45 for o in rows))
    st["status"] = "ok" if st["bad_enum"] == 0 and st["bad_num"] <= max(2, 0.1 * len(rows)) and len(genes) == nh else "check"
    return st, rows
if __name__ == "__main__":
    d = sys.argv[1].rstrip("/"); bs = sys.argv[2:] or sorted(os.path.basename(f)[:-7] for f in glob.glob(d + "/*.in.txt"))
    S = pd.DataFrame([check(d, b)[0] for b in bs]); S.to_csv(d + "/status.csv", index=False)
    print(S.status.value_counts().to_dict(), "| rows", int(S.rows.sum()), "of", int(S.n.sum()), "| bad enum", int(S.bad_enum.sum()), "| number faults", int(S.bad_num.sum()), "| over 45 words", int(S.long.sum()))
    if len(S) <= 12: print(S.to_string(index=False))
