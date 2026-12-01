"""Plot current OMIA judge concordance from the public per-variant CSVs.

No inference or judging is performed. Requires matplotlib and an explicit output
directory; source CSVs are resolved relative to this script, not the working directory.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "analyses" / "generated_tables"
SPECIES = (
    ("canis_lupus_familiaris", "Dog"),
    ("felis_catus", "Cat"),
    ("gallus_gallus", "Chicken"),
)


def read_results(path: Path, kind: str) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"species", "chrom", "pos", "ref", "alt", "concordance",
                    "judge", "rationale_names_mechanism"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"{path}: missing columns {required - set(reader.fieldnames or [])}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"{path}: empty input")
    seen = set()
    for line, row in enumerate(rows, start=2):
        if row["species"] not in dict(SPECIES):
            raise ValueError(f"{path}:{line}: unsupported species")
        if row["concordance"] not in {"CONCORDANT", "DISCORDANT"}:
            raise ValueError(f"{path}:{line}: expected a binary concordance label")
        if row["rationale_names_mechanism"] not in {"True", "False"}:
            raise ValueError(f"{path}:{line}: invalid mechanism-availability flag")
        if not row["judge"].strip():
            raise ValueError(f"{path}:{line}: missing judge")
        position = int(row["pos"])
        if position < 1 or not row["chrom"].strip():
            raise ValueError(f"{path}:{line}: invalid genomic position")
        ref, alt = row["ref"].upper(), row["alt"].upper()
        if not ref or not alt or set(ref + alt) - set("ACGT") or ref == alt:
            raise ValueError(f"{path}:{line}: invalid alleles")
        if kind == "SNV" and (len(ref) != 1 or len(alt) != 1):
            raise ValueError(f"{path}:{line}: non-SNV in SNV table")
        key = (row["species"], row["chrom"].removeprefix("chr"), position, ref, alt)
        if key in seen:
            raise ValueError(f"{path}:{line}: duplicate variant {key}")
        seen.add(key)
    return rows


def summarize(rows: list[dict[str, str]], kind: str) -> list[dict]:
    summaries = []
    for species, label in (*SPECIES, ("all", "All species")):
        subset = rows if species == "all" else [r for r in rows if r["species"] == species]
        if not subset:
            raise ValueError(f"{kind}: no rows for {species}")
        concordant = sum(r["concordance"] == "CONCORDANT" for r in subset)
        named = [r for r in subset if r["rationale_names_mechanism"] == "True"]
        summaries.append(dict(variant_type=kind, species=species, species_label=label,
                              n=len(subset), concordant=concordant,
                              percent=100 * concordant / len(subset),
                              n_named=len(named),
                              concordant_named=sum(r["concordance"] == "CONCORDANT" for r in named)))
    total = summaries[-1]
    for field in ("n", "concordant", "n_named", "concordant_named"):
        if sum(s[field] for s in summaries[:-1]) != total[field]:
            raise ValueError(f"{kind}: inconsistent {field} denominator")
    return summaries


def render(summaries: list[dict], output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Serif", "font.size": 10,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                         "figure.facecolor": "white", "axes.facecolor": "white",
                         "text.color": "#222222", "axes.labelcolor": "#222222"})
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 4.8), sharex=True)
    for ax, kind in zip(axes, ("SNV", "Indel")):
        records = [r for r in summaries if r["variant_type"] == kind]
        total = records[-1]
        ax.set_title(f"{kind}s: {total['concordant']}/{total['n']} concordant ({total['percent']:.1f}%)",
                     loc="left", fontsize=11)
        for y, row in enumerate(records[:-1]):
            ax.scatter(row["percent"], y, color="#666666", s=32, zorder=3)
            ax.text(row["percent"] + 1.4, y,
                    f"{row['percent']:.1f}%  ({row['concordant']}/{row['n']})",
                    va="center", fontsize=10)
        ax.set_yticks(range(len(SPECIES)), [label for _, label in SPECIES])
        ax.set_ylim(2.5, -0.6)
        ax.set_xlim(0, 125)
        ax.set_xticks([0, 20, 40, 60, 80, 100])
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_bounds(0, 100)
        ax.spines["bottom"].set_color("#999999")
        ax.tick_params(axis="y", length=0)
        ax.tick_params(axis="x", labelsize=9, color="#999999")
    axes[-1].set_xlabel("Concordant with OMIA text (%)")
    fig.suptitle("Agreement with OMIA descriptions", fontsize=12, x=0.12, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96), h_pad=1.4)
    for extension in ("pdf", "svg", "png"):
        fig.savefig(output / f"FigS1_omia_concordance.{extension}", dpi=300)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snv-csv", type=Path, default=SOURCES / "omia_snv_judge_claude_sonnet.csv")
    parser.add_argument("--indel-csv", type=Path, default=SOURCES / "omia_indel_judge_claude_sonnet_real_alleles.csv")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    summaries, inputs, judges = [], {}, set()
    for kind, source in (("SNV", args.snv_csv), ("Indel", args.indel_csv)):
        rows = read_results(source, kind)
        summaries.extend(summarize(rows, kind))
        judges.update(r["judge"] for r in rows)
        inputs[kind] = {"path": str(source.resolve()), "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                        "n": len(rows)}
    if len(judges) != 1:
        raise ValueError(f"Expected one shared judge; found {sorted(judges)}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    render(summaries, args.output_dir)
    with (args.output_dir / "FigS1_counts.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)
    provenance = {"script": str(Path(__file__).resolve()), "inputs": inputs,
                  "judge": next(iter(judges)), "metric": "binary concordance with OMIA text",
                  "processing": "aggregate saved verdicts; no inference or judging"}
    (args.output_dir / "FigS1_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"Wrote current OMIA concordance to {args.output_dir}")


if __name__ == "__main__":
    main()
