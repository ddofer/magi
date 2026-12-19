"""Detailed judge agreement, stratified bootstrap CIs, and optional human review.

Existing model labels are reused; no API calls. Outputs have a c4_validation_ prefix.
Example: --reviewer Stav=review_Stav.xlsx --reviewer Michal=review_Michal.xlsx
         --consensus review_consensus.xlsx
Consensus must be supplied after human adjudication; it is never inferred by voting.
NOT_APPLICABLE stays separate in four-class metrics. Binary means support
(CONCORDANT/PARTIAL) versus no support (DISCORDANT/NOT_APPLICABLE), not discordance.
"""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "revision/manual_review"
OUT = ROOT / "revision/analyses/out"
CLASSES = ["CONCORDANT", "PARTIAL", "DISCORDANT", "NOT_APPLICABLE"]


def checked_calls(frame, ids, label_column):
    if not frame.review_id.is_unique or frame.review_id.isna().any():
        raise ValueError("Missing or duplicate review_id")
    if not set(frame.review_id) <= set(ids):
        raise ValueError("Unknown review_id; use the existing 85-variant sheet")
    calls = frame.set_index("review_id")[label_column].astype("string").str.strip().str.upper().replace("", pd.NA).dropna()
    if not set(calls) <= set(CLASSES):
        raise ValueError(f"Invalid calls: {set(calls) - set(CLASSES)}")
    return calls


def read_human(path, ids):
    if path.suffix.lower() == ".xlsx":
        df = pd.read_excel(path, sheet_name="Review").rename(columns={"ID": "review_id", "YOUR CALL": "reviewer_call"})
    else:
        df = pd.read_csv(path)
    return checked_calls(df, ids, "reviewer_call")


def metrics(matrix):
    """Rows are reference categories; columns are comparison categories."""
    m = np.asarray(matrix, float)
    n = m.sum()
    if not n:
        return np.full(18, np.nan)
    exact = np.trace(m) / n
    expected = (m.sum(0) * m.sum(1)).sum() / n**2
    kappa = (exact - expected) / (1 - expected) if expected < 1 else np.nan
    b = np.array([[m[:2, :2].sum(), m[:2, 2:].sum()], [m[2:, :2].sum(), m[2:, 2:].sum()]])
    binary = np.trace(b) / n
    be = (b.sum(0) * b.sum(1)).sum() / n**2
    bk = (binary - be) / (1 - be) if be < 1 else np.nan
    values = [exact, kappa, binary, bk, m[:, 0].sum()/n, m[:, :2].sum()/n]
    for i in range(4):
        r, p, tp = m[i].sum(), m[:, i].sum(), m[i, i]
        values.extend([tp/r if r else np.nan, tp/p if p else np.nan, 2*tp/(r+p) if r+p else np.nan])
    return np.asarray(values)


def confusion(a, b):
    m = np.zeros((4, 4), int)
    np.add.at(m, ([CLASSES.index(x) for x in a], [CLASSES.index(x) for x in b]), 1)
    return m


def interval(values):
    finite = np.asarray(values)[np.isfinite(values)]
    return np.quantile(finite, [.025, .975]) if len(finite) else [np.nan, np.nan]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reviewer", action="append", default=[], metavar="NAME=PATH")
    parser.add_argument("--consensus", type=Path)
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--output-dir", type=Path, default=OUT)
    args = parser.parse_args()
    if args.bootstrap < 0:
        parser.error("--bootstrap must be nonnegative")
    key = pd.read_csv(ROOT / "revision/manual_review/judge_labels.csv").set_index("review_id")
    weights = json.loads((D / "population_class_weights.json").read_text())
    raters = {"gemini": key.concordance}
    for directory in sorted(D.glob("*_judge")):
        records = [r for f in sorted(directory.glob("batch_*.json")) for r in json.loads(f.read_text())]
        calls = checked_calls(pd.DataFrame(records), key.index, "concordance")
        if set(calls.index) != set(key.index):
            raise ValueError(f"Incomplete model judge: {directory.name}")
        raters[directory.name.removesuffix("_judge")] = calls
    humans = []
    for spec in args.reviewer:
        name, path = spec.split("=", 1)
        if name in raters or name == "consensus":
            raise ValueError(f"Duplicate/reserved rater name: {name}")
        raters[name] = read_human(Path(path), key.index)
        humans.append(name)
    if args.consensus:
        raters["consensus"] = read_human(args.consensus, key.index)
    models = [m for m in raters if m not in humans and m != "consensus"]  # gemini plus any *_judge dirs present
    pairs = list(itertools.combinations(models, 2))
    pairs += list(itertools.combinations(humans, 2))
    pairs += [(h, model) for h in humans + (["consensus"] if args.consensus else []) for model in models]
    names = ["exact_agreement", "kappa_four_class", "support_agreement", "kappa_support", "comparison_concordant_share", "comparison_support_share"]
    names += [f"{cat}_{metric}" for cat in CLASSES for metric in ["recall", "precision", "f1"]]
    summaries, matrices, perclass = [], [], []
    rng = np.random.default_rng(20260914)
    for reference, comparison in pairs:
        joined = key.join(raters[reference].rename("reference")).join(raters[comparison].rename("comparison"))
        for vt in ["SNV", "indel"]:
            for stratum in ["judge-stratified", "benign-supplement"]:
                target = joined[(joined.variant_class == vt) & (joined.stratum == stratum)]
                d = target.dropna(subset=["reference", "comparison"])
                if d.empty:
                    continue
                raw = confusion(d.reference, d.comparison)
                cells = [(g, confusion(part.reference, part.comparison)) for g, part in d.groupby("concordance")]
                complete = len(d) == len(target)
                weighted = complete and stratum == "judge-stratified" and set(g for g, _ in cells) == set(weights[vt])
                bases = [("sample", raw)]
                if weighted:
                    bases.append(("population_reweighted", sum(weights[vt][g] * m / m.sum() for g, m in cells)))
                meta = dict(reference=reference, comparison=comparison, variant_class=vt, stratum=stratum, n=len(d), expected_n=len(target), complete=complete)
                boots = {basis: [] for basis, _ in bases}
                for _ in range(args.bootstrap):
                    drawn = [(g, rng.multinomial(int(m.sum()), (m/m.sum()).ravel()).reshape(4, 4)) for g, m in cells]
                    boots["sample"].append(metrics(sum(m for _, m in drawn)))
                    if weighted:
                        boots["population_reweighted"].append(metrics(sum(weights[vt][g] * m/m.sum() for g, m in drawn)))
                for basis, matrix in bases:
                    for idx, (name, value) in enumerate(zip(names, metrics(matrix))):
                        samples = np.asarray(boots[basis])[:, idx] if args.bootstrap else []
                        lo, hi = interval(samples)
                        summaries.append(dict(**meta, basis=basis, metric=name, estimate=value, ci95_low=lo, ci95_high=hi))
                    for i, cat in enumerate(CLASSES):
                        den_r, den_p = matrix[i].sum(), matrix[:, i].sum()
                        tp = matrix[i, i]
                        recall = tp/den_r if den_r else np.nan
                        precision = tp/den_p if den_p else np.nan
                        f1 = 2*tp/(den_r+den_p) if den_r+den_p else np.nan
                        perclass.append(dict(**meta, basis=basis, category=cat, reference_share=den_r/matrix.sum(), recall=recall, precision=precision, f1=f1))
                        for j, called in enumerate(CLASSES):
                            matrices.append(dict(**meta, basis=basis, reference_call=cat, comparison_call=called, value=matrix[i, j]))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for suffix, records in [("metrics", summaries), ("confusion", matrices), ("classes", perclass)]:
        pd.DataFrame(records).to_csv(args.output_dir / f"c4_validation_{suffix}.csv", index=False)
    print(f"Human reviewers supplied: {len(humans)}; consensus supplied: {bool(args.consensus)}")
    print("Incomplete sheets: complete-case sample metrics only; population estimates withheld.")
    print("CIs: percentile bootstrap within original Gemini sampling strata, fixed seed; variant-level, not gene-clustered.")
    print("Precision/recall use the named reference rater; model-model values are not biological accuracy.")
    summary = pd.DataFrame(summaries)
    print(summary[(summary.basis == "population_reweighted") & (summary.metric == "comparison_support_share")].to_string(index=False))


if __name__ == "__main__":
    main()
