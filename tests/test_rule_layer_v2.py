"""Rule set v2: opt-in, frozen v1 default, new rules and guards, derived features, RNA tags."""

from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "clinvar_pipeline/vendor"))
sys.path.insert(0, str(ROOT / "clinvar_pipeline/scripts"))
sys.path.insert(0, str(ROOT / "clinvar_pipeline"))
import nt_mechanism_assignment as nma  # noqa: E402


def assign(df, vt, ruleset):
    return nma.assign_mechanisms_vectorized(df.copy(), nma.get_hypothesis_logic(vt, ruleset))


def sigmoid(x):
    return 1 / (1 + np.exp(-x))


class DefaultsTest(unittest.TestCase):
    def test_default_is_published_v1(self):
        self.assertEqual(nma.RULESET_DEFAULT, "v1")
        self.assertEqual(len(nma.get_hypothesis_logic("snp")), 37)
        self.assertEqual(len(nma.get_hypothesis_logic("indel")), 38)
        self.assertIn("SEQUENCE_CONSTRAINED", nma.get_hypothesis_logic("snp"))

    def test_v1_cannot_be_mutated_through_returned_rules(self):
        nma.get_hypothesis_logic("snp")["START_LOSS"]["primary"][0]["threshold"] = -99
        self.assertEqual(nma.get_hypothesis_logic("snp")["START_LOSS"]["primary"][0]["threshold"], -0.15)

    def test_v2_counts_and_no_dead_rules(self):
        for vt, n in (("snp", 34), ("indel", 39)):
            self.assertEqual(len(nma.get_hypothesis_logic(vt, "v2")), n)
            table = nma.rule_table(vt, "v2")
            self.assertTrue(table["can_be_assigned"].all(), table.loc[~table["can_be_assigned"], "mechanism"].unique())
        self.assertNotIn("SEQUENCE_CONSTRAINED", nma.get_hypothesis_logic("snp", "v2"))


class RulesTest(unittest.TestCase):
    def test_snv_llr_rule_only_in_v1(self):
        df = pd.DataFrame({"LLR": [-5.0], "MLM_Prior": [0.9], "REF_BED_ORF": [0.9]})
        self.assertEqual(assign(df, "snp", "v1")["NT_Mechanism"][0], "SEQUENCE_CONSTRAINED")
        self.assertEqual(assign(df, "snp", "v2")["NT_Mechanism"][0], "UNCERTAIN_SIGNIFICANCE")

    def test_splice_site_weakened_needs_site_present(self):
        df = pd.DataFrame({"D_BED_splice_donor": [-0.1, -0.1], "REF_BED_splice_donor": [0.7, 0.3]})
        out = assign(df, "snp", "v2")
        self.assertEqual(list(out["NT_Mechanism"]), ["SPLICE_SITE_WEAKENED", "SPLICE_CHANGE"])
        self.assertEqual(out["NT_Rule"][0], "splice_donor<=-0.08 [REF_splice_donor>=0.50] [obs -0.100]")

    def test_regulatory_rules_split_by_coding_context(self):
        df = pd.DataFrame({"D_BED_enhancer_Tissue_specific": [-0.3, -0.3, 0.3], "REF_BED_ORF": [0.2, 0.9, 0.9]})
        out = assign(nma.add_derived_features(df, "snp"), "snp", "v2")
        self.assertEqual(list(out["NT_Mechanism"]), [
            "ENHANCER_DESTRUCTION", "EXONIC_REGULATORY_ELEMENT_LOSS", "EXONIC_REGULATORY_ELEMENT_GAIN"])

    def test_tier4_regulatory_labels_follow_largest_element_change(self):
        df = pd.DataFrame({"D_BED_enhancer_Tissue_specific": [-0.12, 0.12, 0.12],
                           "D_BED_CTCF-bound": [0.0, 0.0, -0.15], "REF_BED_ORF": [0.2, 0.2, 0.2]})
        d = nma.add_derived_features(df, "snp")
        self.assertEqual(list(d["REG_dominant_sign"]), [-1, 1, -1])
        self.assertEqual(list(assign(d, "snp", "v2")["NT_Mechanism"]), [
            "REGULATORY_ELEMENT_LOSS", "REGULATORY_ELEMENT_GAIN", "CTCF_BOUNDARY_DISRUPTION"])

    def test_engine_derives_regulatory_sign_when_absent(self):
        df = pd.DataFrame({"D_BED_promoter_Tissue_specific": [-0.12], "REF_BED_ORF": [0.2]})
        self.assertEqual(assign(df, "snp", "v2")["NT_Mechanism"][0], "REGULATORY_ELEMENT_LOSS")

    def test_exonic_regulatory_never_displaces_exon_evidence(self):
        df = pd.DataFrame({"D_BED_promoter_Tissue_specific": [0.18], "D_BED_exon": [0.12], "REF_BED_ORF": [0.9]})
        out = assign(nma.add_derived_features(df, "snp"), "snp", "v2")
        self.assertEqual(out["NT_Mechanism"][0], "EXON_CHANGE")
        self.assertIn("EXONIC_REGULATORY_ELEMENT_GAIN(P4)", out["NT_All_Mechanisms"][0])

    def test_utr_disruption_is_a_loss_on_either_strand(self):
        df = pd.DataFrame({"D_BED_5UTR+": [-0.2, 0.0, 0.0], "D_BED_5UTR-": [0.0, -0.2, 0.2], "REF_BED_ORF": [0.1] * 3})
        self.assertEqual(list(assign(df, "snp", "v2")["NT_Mechanism"]),
                         ["UTR5_DISRUPTION", "UTR5_DISRUPTION", "UTR_CHANGE"])

    def test_specific_splice_rules_come_before_weakened(self):
        df = pd.DataFrame({"D_BED_splice_donor": [-0.14], "REF_BED_splice_donor": [0.7], "D_BED_intron": [0.22]})
        out = assign(df, "snp", "v2")
        self.assertEqual(out["NT_Mechanism"][0], "SPLICE_INDUCED_INTRONIZATION")
        self.assertIn("SPLICE_SITE_WEAKENED(P1)", out["NT_All_Mechanisms"][0])

    def test_intronization_from_either_splice_site(self):
        df = pd.DataFrame({"D_BED_splice_donor": [-0.12, 0.0], "D_BED_splice_acceptor": [0.0, -0.12],
                           "D_BED_intron": [0.25, 0.25]})
        self.assertEqual(list(assign(df, "snp", "v2")["NT_Mechanism"]), ["SPLICE_INDUCED_INTRONIZATION"] * 2)

    def test_no_intron_retention_label_in_v2(self):
        names = set(nma.get_hypothesis_logic("snp", "v2")) | set(nma.get_hypothesis_logic("indel", "v2"))
        self.assertFalse({n for n in names if "RETENTION" in n})

    def test_exonization_needs_a_splice_change(self):
        df = pd.DataFrame({"D_BED_exon": [0.2, 0.2], "D_BED_intron": [-0.15, -0.15],
                           "D_BED_splice_acceptor": [0.0, 0.12]})
        self.assertEqual(list(assign(df, "snp", "v2")["NT_Mechanism"]), ["EXON_CHANGE", "SPLICE_INDUCED_EXONIZATION"])

    def test_cryptic_orf_gain_only_outside_the_orf(self):
        df = pd.DataFrame({"D_BED_ORF": [0.25, 0.25], "REF_BED_ORF": [0.3, 0.7]})
        self.assertEqual(list(assign(df, "snp", "v2")["NT_Mechanism"]), ["CRYPTIC_ORF_GAIN", "UNCERTAIN_SIGNIFICANCE"])

    def test_missing_coding_context_fails_both_guards(self):
        df = pd.DataFrame({"D_BED_enhancer_Tissue_specific": [-0.3, -0.3, -0.3], "REF_BED_ORF": [np.nan, 0.2, 0.9]})
        self.assertEqual(list(assign(df, "snp", "v2")["NT_Mechanism"]), [
            "UNCERTAIN_SIGNIFICANCE", "ENHANCER_DESTRUCTION", "EXONIC_REGULATORY_ELEMENT_LOSS"])
        no_column = pd.DataFrame({"D_BED_enhancer_Tissue_specific": [-0.3]})
        self.assertEqual(assign(no_column, "snp", "v2")["NT_Mechanism"][0], "UNCERTAIN_SIGNIFICANCE")

    def test_regulatory_direction_compares_elements_relative_to_their_floor(self):
        # enhancer -0.105 is below its 0.11 floor; promoter +0.09 passes its 0.08 floor
        df = pd.DataFrame({"D_BED_enhancer_Tissue_specific": [-0.105], "D_BED_promoter_Tissue_specific": [0.09],
                           "REF_BED_ORF": [0.2]})
        self.assertEqual(assign(df, "snp", "v2")["NT_Mechanism"][0], "REGULATORY_ELEMENT_GAIN")

    def test_element_rules_defer_to_contradicting_dnase(self):
        df = pd.DataFrame({"D_BED_enhancer_Tissue_specific": [-0.3, -0.3, -0.3],
                           "LFC_max_abs_DNase": [1.5, -1.5, np.nan], "REF_BED_ORF": [0.1] * 3})
        self.assertEqual(list(assign(df, "snp", "v2")["NT_Mechanism"]), [
            "ACCESSIBILITY_GAIN", "ENHANCER_DESTRUCTION", "ENHANCER_DESTRUCTION"])

    def test_accessibility_rules_non_coding_only(self):
        df = pd.DataFrame({"LFC_max_abs_DNase": [-1.5, 1.5, -1.5, -0.5], "REF_BED_ORF": [0.1, 0.1, 0.9, 0.1]})
        out = assign(df, "snp", "v2")
        self.assertEqual(list(out["NT_Mechanism"]), [
            "ACCESSIBILITY_LOSS", "ACCESSIBILITY_GAIN", "UNCERTAIN_SIGNIFICANCE", "UNCERTAIN_SIGNIFICANCE"])


class IndelFeaturesTest(unittest.TestCase):
    def setUp(self):
        self.df = pd.DataFrame({
            "chrom": ["chr1"] * 5, "pos": [100, 200, 300, 400, 500],
            "ref": ["AC", "AC", "ACGT", "AC", "A"], "alt": ["A", "A", "A", "A", "AT"],
            "REF_BED_ORF": [0.9, 0.9, 0.9, 0.2, 0.9],
        })
        self.ptc = pd.DataFrame({"chrom": ["1", "chr1"], "pos": [100, 200], "ref": ["AC", "AC"],
                                 "alt": ["A", "A"], "nmd_predicted": [True, False]})

    def test_frameshift_and_inframe_from_allele_lengths(self):
        d = nma.add_derived_features(self.df.copy(), "indel")
        self.assertEqual(list(d["FS_frameshift"]), [1, 1, 0, 1, 1])
        self.assertEqual(list(d["FS_inframe"]), [0, 0, 1, 0, 0])

    def test_nmd_split_with_ptc_table(self):
        d = nma.add_derived_features(self.df.copy(), "indel", ptc_table=self.ptc)
        out = assign(d, "indel", "v2")
        # row 4 is outside the predicted ORF; row 5 is a frameshift the table lacks -> generic FRAMESHIFT
        self.assertEqual(list(out["NT_Mechanism"]), [
            "FRAMESHIFT_NMD", "FRAMESHIFT_NMD_ESCAPE", "INFRAME_INDEL", "UNCERTAIN_SIGNIFICANCE", "FRAMESHIFT"])
        self.assertEqual(list(d["PTC_in_table"]), [1, 1, 0, 0, 0])
        self.assertEqual(list(out["NT_Model_Mechanism"][:2]), ["UNCERTAIN_SIGNIFICANCE"] * 2)

    def test_nmd_call_when_every_variant_is_in_the_ptc_table(self):
        d = nma.add_derived_features(self.df.iloc[:2].copy(), "indel", ptc_table=self.ptc)
        self.assertEqual(list(d["NMD_predicted"]), [1, 0])
        self.assertEqual(list(d["NMD_escape"]), [0, 1])

    def test_plain_frameshift_without_ptc_table(self):
        d = nma.add_derived_features(self.df.copy(), "indel")
        out = assign(d, "indel", "v2")
        self.assertEqual(list(out["NT_Mechanism"]), [
            "FRAMESHIFT", "FRAMESHIFT", "INFRAME_INDEL", "UNCERTAIN_SIGNIFICANCE", "FRAMESHIFT"])


class TrackFeaturesTest(unittest.TestCase):
    """Stored BigWig values are sigmoid(softplus output); features invert that."""

    TISSUES = ["liver", "brain", "lung", "skin", "kidney"]

    def meta(self):
        rows = [{"file_id": f"{t}{r}", "assay": "RNA-seq", "dataset": "gtex", "tissue": t}
                for t in self.TISSUES for r in (1, 2)]
        rows += [{"file_id": f"dn{k}", "assay": "DNase-seq", "dataset": "encode_v3", "tissue": "x"} for k in (1, 2)]
        return pd.DataFrame(rows)

    def frame(self, down_tissues):
        cols = {}
        for t in self.TISSUES:
            for r in (1, 2):
                ref, alt = 2.0, (0.5 if t in down_tissues else 2.0)
                cols[f"REF_BW_{t}{r}"] = [sigmoid(ref)]
                cols[f"D_BW_{t}{r}"] = [sigmoid(alt) - sigmoid(ref)]
        cols.update({"REF_BW_dn1": [sigmoid(3.0)], "D_BW_dn1": [sigmoid(0.5) - sigmoid(3.0)],
                     "REF_BW_dn2": [1.0], "D_BW_dn2": [0.0]})  # dn2 saturated: skipped
        return pd.DataFrame(cols)

    def test_rna_tags_name_tissues(self):
        meta = self.meta()
        broad = nma.add_derived_features(self.frame(self.TISSUES), "snp", track_metadata=meta)
        one = nma.add_derived_features(self.frame(["liver"]), "snp", track_metadata=meta)
        self.assertEqual(broad["EXPR_n_tissues_tested"][0], 5)
        self.assertEqual(nma.rna_tags(broad)[0], "RNA_LOSS_BROAD")
        self.assertEqual(nma.rna_tags(one)[0], "RNA_LOSS_TISSUE_SPECIFIC[liver]")

    def test_saturated_tissues_bounded_or_reported(self):
        tissues = self.TISSUES + ["colon", "spleen"]
        meta = pd.DataFrame([{"file_id": f"{t}{r}", "assay": "RNA-seq", "dataset": "gtex", "tissue": t}
                             for t in tissues for r in (1, 2)])
        cols = {}
        for t in tissues:
            for r in (1, 2):
                # liver: both alleles saturated (untestable); brain: REF saturated, ALT not (certain loss)
                ref, alt = {"liver": (1.0, 1.0), "brain": (1.0, sigmoid(2.0))}.get(t, (sigmoid(2.0), sigmoid(2.0)))
                cols[f"REF_BW_{t}{r}"], cols[f"D_BW_{t}{r}"] = [ref], [alt - ref]
        d = nma.add_derived_features(pd.DataFrame(cols), "snp", track_metadata=meta)
        self.assertEqual((d["EXPR_n_tissues_tested"][0], d["EXPR_down_tissues"][0], d["EXPR_saturated_tissues"][0]),
                         (6, "brain", "liver"))
        self.assertEqual(nma.rna_tags(d)[0], "RNA_LOSS_TISSUE_SPECIFIC[brain; not testable: liver]")

    def test_dnase_lfc_inverts_sigmoid_and_skips_saturated(self):
        d = nma.add_derived_features(self.frame([]), "snp", track_metadata=self.meta())
        self.assertAlmostEqual(d["LFC_max_abs_DNase"][0], np.log2(1.5) - np.log2(4.0), places=6)


class ExportTest(unittest.TestCase):
    def test_v2_paper_table_shows_guards(self):
        import export_rule_table as ert
        table = pd.concat([nma.rule_table("snp", "v2"), nma.rule_table("indel", "v2")], ignore_index=True)
        paper = ert.paper_table(table).set_index("Mechanism (NT_Mechanism)")
        self.assertIn("element present at Ref", paper.loc["SPLICE_SITE_WEAKENED", "Any of (OR)"])
        self.assertEqual(paper.loc["FRAMESHIFT_NMD", "Applies to"], "Indel")
        self.assertIn("DNase", paper.loc["ACCESSIBILITY_LOSS", "Any of (OR)"])


if __name__ == "__main__":
    unittest.main()
