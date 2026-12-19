"""QA for independent-judge outputs: every gene symbol named in a judge's reason must appear in that variant's prompt file.
Flags batches where the judge mixed up review_ids. Run before manual_review_agreement.py."""
import glob, re
from common import *
D = ROOT / "revision/manual_review"
sheet = pd.read_csv(D / "review_sheet.csv").set_index("review_id")
gene_re = re.compile(r"\b[A-Z][A-Z0-9]{2,}[0-9A-Z]*\b")
STOP = {"BED", "BW", "MLM", "LLR", "ORF", "UTR", "CAGE", "KL", "EMB", "SNV", "SNP", "NT", "ACMG", "PVS1", "PP3", "PM2", "REVEL", "CADD", "PTC", "LOF", "DNA", "RNA", "NMD", "SOP", "IMAGENE", "ME", "RAI", "NK", "STRONG", "WEAK", "MODERATE", "ABSENT", "PARTIAL", "CONCORDANT", "DISCORDANT", "NOT", "APPLICABLE", "JSON", "CI", "AF", "UK", "GRCH38", "HEPG2", "CD34", "CD133", "ADP", "NADPH", "DHA", "RPE", "EGF", "SPLICEAI", "H3K4ME3", "H3K27AC", "DNASE", "ATAC", "GTEX", "ENCODE", "FANTOM5", "VUS", "PM5", "PS2", "PS4", "PP2"}
bad = []
for f in sorted(glob.glob(str(D / "*_judge/batch_*.json"))):
    n_checked = n_bad = 0
    for x in json.load(open(f)):
        rid = x["review_id"]; text = sheet.loc[rid, "judge_input"] + " " + str(sheet.loc[rid, "GeneSymbol"])
        genes = {g for g in gene_re.findall(x.get("reason", "")) if g not in STOP and not g.startswith("H3K") and not re.fullmatch(r"[A-Z]\d+[A-Z]", g)}  # skip p.X123Y shorthand
        if not genes: continue
        n_checked += 1
        missing = {g for g in genes if g not in text}
        if missing: n_bad += 1; bad.append((Path(f).parent.name, Path(f).name, rid, sorted(missing)))
    print(f"{Path(f).parent.name}/{Path(f).name}: {n_checked} reasons name a gene, {n_bad} name a gene absent from that variant's prompt")
for b in bad: print("  MISMATCH", b)
if bad:
    raise SystemExit("Judge batch QA failed; inspect mismatched IDs before reporting agreement.")
