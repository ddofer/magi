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
        self.assertEqual(out["NT_Mechanism"].tolist(), ["EXON_LOSS"] + ["UNCERTAIN_SIGNIFICANCE"] * 3)
        self.assertEqual(out["NT_Scored"].tolist(), [True, False, False, False])
        self.assertIn("No scorable rule inputs", app_interpretation.render_app_mechanism(out.iloc[1]))

    def test_reports_primary_trigger_and_other_matches(self):
        raw = pd.DataFrame({
            "ref": ["C", "CT"], "alt": ["T", "C"],
            "D_BED_always_on_exon": [-0.435, 0.0],
            "D_BED_exon": [-0.566, 0.0],
            "D_BED_ORF": [-0.537, 0.0],
            "MLM_KL_max": [0.0, 2.1],
            "EMB_cosine_dist": [0.01, 0.3],
        })
        out = app_interpretation.assign_app_mechanisms(raw)
        self.assertEqual(out["NT_Mechanism"].tolist(), ["CONSTITUTIVE_EXON_LOSS", "SEQUENCE_CONSTRAINED"])
        self.assertIn("EMBEDDING_DISRUPTED(P5)", out["NT_All_Mechanisms"].iloc[1])
        text = app_interpretation.render_app_mechanism(out.iloc[0])
        self.assertIn("constitutive exon loss", text)
        self.assertIn("always_on_exon=-0.435", text)
        self.assertIn("Other matches", text)
        self.assertIn("coding loss", text)


if __name__ == "__main__":
    unittest.main()
