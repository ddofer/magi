"""Second read of 40 random batches (run/repeat) against the first read. Prints agreement per field; writes out/repeat_read_agreement.csv."""
import sys, os, glob, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate import check
from sklearn.metrics import cohen_kappa_score
R = "/storage/users/ddofer/magi_readings_v1/"; d = R + "run/repeat"; rows = []
for f in sorted(glob.glob(d + "/*.in.txt")):
    b = os.path.basename(f)[:-7]; st, r = check(d, b)
    if st["status"] != "ok": print("skipped", st); continue
    key = pd.read_csv(f"{d}/{b}.map.tsv", sep="\t").set_index("id").key.to_dict()
    rows += [dict(key=key[o["id"]], **{k: o.get(k, "") for k in ("mechanism", "strength", "rule_check", "unusual_type", "test", "damage")}) for o in r]
x = pd.DataFrame(rows).merge(pd.read_parquet(R + "out/readings.parquet"), on="key", suffixes=("_2", "_1")); out = []
for k in ("mechanism", "strength", "rule_check", "test", "damage"):
    out.append(dict(field=k, same=round((x[k + "_1"] == x[k + "_2"]).mean(), 3), kappa=round(cohen_kappa_score(x[k + "_1"].astype(str), x[k + "_2"].astype(str)), 2)))
out.append(dict(field="damage within 1", same=round(((x.damage_1 - x.damage_2).abs() <= 1).mean(), 3)))
h1, h2 = x.damage_1 >= 4, x.damage_2 >= 4
out.append(dict(field="damage 4-5 (yes/no)", same=round((h1 == h2).mean(), 3), kappa=round(cohen_kappa_score(h1, h2), 2)))
f1, f2 = x.unusual_type_1 != "", x.unusual_type_2 != ""
out.append(dict(field="flagged unusual (yes/no)", same=round((f1 == f2).mean(), 3), kappa=round(cohen_kappa_score(f1, f2), 2)))
O = pd.DataFrame(out); O.to_csv(R + "out/repeat_read_agreement.csv", index=False)
print("variants read twice:", len(x), "| batches:", x.batch.nunique()); print(O.to_string(index=False))
print("flagged in the first read:", int(f1.sum()), "| also flagged in the second:", int((f1 & f2).sum()), "| flagged only in the second:", int((~f1 & f2).sum()))
