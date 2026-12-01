"""Rule layer: provenance columns and the exported rule table."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "clinvar_pipeline/vendor"))
from nt_mechanism_assignment import assign_mechanisms_vectorized, get_hypothesis_logic, rule_table

spec = spec_from_file_location("app_interpretation", ROOT / "gradio_app/interpretation.py")
app_interpretation = module_from_spec(spec)
spec.loader.exec_module(app_interpretation)


class RuleLayerTest(unittest.TestCase):
    def test_provenance_columns(self):
        df = pd.DataFrame({
            "D_BED_exon": [0.2, np.nan, 0.01],
            "D_BED_intron": [-0.12, np.nan, 0.0],
            "LLR": [0.0, np.nan, -0.1],
            "MLM_Prior": [0.5, np.nan, 0.5],
        })
        out = assign_mechanisms_vectorized(df, get_hypothesis_logic("snp"))
        self.assertEqual(list(out["NT_Mechanism"]),
                         ["SPLICE_INDUCED_EXONIZATION", "UNCERTAIN_SIGNIFICANCE", "UNCERTAIN_SIGNIFICANCE"])
        self.assertEqual(list(out["NT_Tier"]), [1, -1, -1])
        self.assertEqual(out["NT_Rule"][0], "exon>=0.15 [obs 0.200] AND intron<=-0.10 [obs -0.120]")
        self.assertEqual(list(out["NT_Scored"]), [True, False, True])

    def test_only_fired_primaries_listed(self):
        df = pd.DataFrame({"D_BED_splice_donor": [-0.3, -0.3], "D_BED_splice_acceptor": [0.0, -0.25]})
        out = assign_mechanisms_vectorized(df, get_hypothesis_logic("snp"))
        self.assertEqual(list(out["NT_Rule"]), [
            "splice_donor<=-0.20 [obs -0.300]",
            "splice_donor<=-0.20 [obs -0.300] OR splice_acceptor<=-0.20 [obs -0.250]",
        ])
        self.assertEqual(list(out["NT_Tier"]), [0, 0])

    def test_rule_table(self):
        for vt in ("snp", "indel"):
            table = rule_table(vt).drop_duplicates("mechanism").set_index("mechanism")
            self.assertEqual(len(table), len(get_hypothesis_logic(vt)))
            self.assertEqual(list(table.index[table["can_be_assigned"] == False]),
                             ["RECIPROCAL_EXON_GAIN_INTRON_LOSS"])
            self.assertEqual(table.loc[["SPLICE_SITE_DESTROYED", "START_LOSS", "STOP_CODON_DISRUPTION"],
                                       "order_within_tier"].tolist(), [0, 1, 2])


class AppRuleLayerTest(unittest.TestCase):
    """The web app's mechanism calls: rule set v2, with the published v1 call alongside."""

    def test_keeps_raw_values_and_skips_wrong_scale_or_missing_inputs(self):
        raw = pd.DataFrame({
            "ref": ["A", "AT", "AA", "A"],
            "alt": ["T", "A", "GG", "T"],
            "D_BED_exon": [-0.3, np.nan, np.inf, -0.4],
            "MLM_logprob_delta": [-1.5, -2.0, 0.5, -1.5],
            "EMB_cosine_dist": [0.9, np.nan, 0.9, 0.9],
            "fetch_error": [None, None, None, "REF mismatch"],
        }, index=[9, 1, 9, 4])
        out = app_interpretation.assign_app_mechanisms(raw)
        pd.testing.assert_frame_equal(out[raw.columns], raw)
        self.assertEqual(out["NT_v1_Mechanism"].tolist(), ["EXON_LOSS"] + ["UNCERTAIN_SIGNIFICANCE"] * 3)
        # A frameshift length alone is not a model output: rows 2-4 have none usable.
        self.assertEqual(out["NT_Scored"].tolist(), [True, False, False, False])
        self.assertEqual(out["NT_Mechanism"].iloc[1:].tolist(), ["UNCERTAIN_SIGNIFICANCE"] * 3)
        self.assertIn("No scorable rule inputs", app_interpretation.render_app_mechanism(out.iloc[1]))

    def test_v2_call_with_the_published_v1_call_alongside(self):
        raw = pd.DataFrame({
            "ref": ["C"], "alt": ["T"],
            "D_BED_always_on_exon": [-0.435], "REF_BED_always_on_exon": [0.9],
            "D_BED_exon": [-0.566], "REF_BED_exon": [0.9],
            "D_BED_ORF": [-0.537], "REF_BED_ORF": [0.9],
            "MLM_KL_max": [0.0],
        })
        out = app_interpretation.assign_app_mechanisms(raw)
        self.assertEqual(out["NT_Mechanism"].iat[0], "CONSTITUTIVE_EXON_LOSS")
        self.assertEqual(out["NT_v1_Mechanism"].iat[0], "CONSTITUTIVE_EXON_LOSS")
        self.assertEqual(out["NT_Context"].iat[0], "in_predicted_ORF")
        text = app_interpretation.render_app_mechanism(out.iloc[0])
        self.assertIn("constitutive exon loss", text)
        self.assertIn("always_on_exon=-0.435", text)
        self.assertIn("Other matches", text)
        self.assertIn("inside the predicted ORF", text)

    def test_presence_guarded_rules_see_the_reference_scores(self):
        raw = pd.DataFrame({"ref": ["G"], "alt": ["C"], "D_BED_splice_donor": [-0.15], "REF_BED_splice_donor": [0.8]})
        self.assertEqual(app_interpretation.assign_app_mechanisms(raw)["NT_Mechanism"].iat[0], "SPLICE_SITE_WEAKENED")

    def test_saved_rows_with_only_their_top_tracks_skip_the_dnase_feature(self):
        # One DNase track: REF 0.5 -> ALT 0.95 is a log2 fold change of about +2 in raw signal.
        raw = pd.DataFrame({
            "ref": ["A", "A"], "alt": ["G", "G"], "D_BED_exon": [0.0, 0.0], "REF_BED_ORF": [0.1, 0.1],
            "REF_BW_ENCSR932KWJ": [0.5, 0.5], "D_BW_ENCSR932KWJ": [0.45, 0.45], "result_source": [None, "saved"],
        })
        calls = app_interpretation.assign_app_mechanisms(raw)["NT_Mechanism"].tolist()
        self.assertEqual(calls[0], "ACCESSIBILITY_GAIN")
        self.assertNotEqual(calls[1], "ACCESSIBILITY_GAIN")

    def test_the_human_ptc_table_is_not_used_for_other_species(self):
        raw = pd.DataFrame({
            "chrom": ["2"], "pos": [61839647], "ref": ["CTG"], "alt": ["C"],
            "D_BED_exon": [-0.01], "REF_BED_ORF": [0.9], "MLM_KL_max": [0.1], "EMB_cosine_dist": [0.01],
        })
        self.assertEqual(app_interpretation.assign_app_mechanisms(raw, human=False)["NT_Mechanism"].iat[0], "FRAMESHIFT")

    def test_no_match_still_shows_the_position(self):
        raw = pd.DataFrame({"ref": ["A"], "alt": ["G"], "D_BED_exon": [0.001], "REF_BED_ORF": [0.9]})
        text = app_interpretation.render_app_mechanism(app_interpretation.assign_app_mechanisms(raw).iloc[0])
        self.assertIn("No rule matched", text)
        self.assertIn("inside the predicted ORF", text)

    def test_frameshift_in_the_orf_is_called_from_the_alleles(self):
        raw = pd.DataFrame({
            "chrom": ["chr1"], "pos": [1000], "ref": ["CT"], "alt": ["C"],
            "D_BED_exon": [-0.01], "REF_BED_ORF": [0.9], "MLM_KL_max": [0.1], "EMB_cosine_dist": [0.01],
        })
        out = app_interpretation.assign_app_mechanisms(raw)
        self.assertEqual(out["NT_Mechanism"].iat[0], "FRAMESHIFT")
        self.assertNotEqual(out["NT_v1_Mechanism"].iat[0], "FRAMESHIFT")
        text = app_interpretation.render_app_mechanism(out.iloc[0])
        self.assertIn("frameshift", text)
        self.assertIn("length change not a multiple of 3", text)
        self.assertNotIn("FS_frameshift", text)

    def test_a_clinvar_frameshift_in_the_bundled_ptc_table_gets_its_nmd_call(self):
        # FAM161A c.1354_1355del: premature stop 5 nt downstream, predicted to trigger NMD.
        raw = pd.DataFrame({
            "chrom": ["chr2"], "pos": [61839647], "ref": ["CTG"], "alt": ["C"],
            "D_BED_exon": [-0.01], "REF_BED_ORF": [0.9], "MLM_KL_max": [0.1], "EMB_cosine_dist": [0.01],
        })
        out = app_interpretation.assign_app_mechanisms(raw)
        self.assertEqual(out["NT_Mechanism"].iat[0], "FRAMESHIFT_NMD")
        self.assertIn("frameshift NMD", app_interpretation.render_app_mechanism(out.iloc[0]))


if __name__ == "__main__":
    unittest.main()
