"""Join reader output to variant keys. Writes out/readings.parquet and out/gene_patterns.parquet; prints what is still missing.
Usage: assemble.py [--list-missing]  (prints the batches to rerun, one 'wave batch' per line)"""
import sys, os, re, json, glob, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate import check
R = "/storage/users/ddofer/magi_readings_v1/"
META = dict(reader_model="claude-opus-5-6", reader_effort="medium", prompt_version="reading_prompt 2026-12-24", rule_set="v2", read_date="2026-12-24")
rows, genes, todo, stat = [], [], [], []
for wave in "apn":
    d = R + f"run/batches_{wave}"
    for f in sorted(glob.glob(d + "/*.in.txt")):
        b = os.path.basename(f)[:-7]; st, r = check(d, b); stat.append(dict(wave=wave, **st))
        if st["status"] != "ok": todo.append((wave, b)); continue
        key = pd.read_csv(f"{d}/{b}.map.tsv", sep="\t").set_index("id").key.to_dict()
        for o in r:
            rows.append(dict(key=key[o["id"]], batch=b, **{k: (str(o.get(k, "")).replace('"', "") if k in ("reading", "unusual", "unsure") else o.get(k, "")) for k in ("mechanism", "strength", "rule_check", "reading", "unusual_type", "unusual", "unsure_type", "unsure", "test", "damage")},
                             number_check="ok" if not o["_bad_num"] else "a quoted number is not in the input: " + o["_bad_num"]))
        hdr = [l[2:].split(" | ")[0] for l in open(f).read().splitlines() if l.startswith("#")]
        gl = [json.loads(l) for l in open(f"{d}/{b}.out.jsonl").read().splitlines() if l.strip() and '"id"' not in l[:10]]
        genes += [dict(gene=h, batch=b, part=g.get("part", ""), pattern=g.get("pattern", "")) for h, g in zip(hdr, gl)]
if "--list-missing" in sys.argv:
    print("\n".join(f"{w} {b}" for w, b in todo)); sys.exit()
S = pd.DataFrame(stat); print(S.groupby(["wave", "status"]).size().unstack(fill_value=0).to_string())
if rows:
    os.makedirs(R + "out", exist_ok=True)
    df = pd.DataFrame(rows).assign(**META); assert df.key.is_unique
    df.to_parquet(R + "out/readings.parquet", index=False); pd.DataFrame(genes).to_parquet(R + "out/gene_patterns.parquet", index=False)
    print("readings:", len(df), "of", int(S.n.sum()), "| gene pattern lines:", len(genes), "| number faults:", int((df.number_check != "ok").sum()))
