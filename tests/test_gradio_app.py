"""Behaviour of the gradio_app modules that does not need a model."""

from contextlib import redirect_stdout
import importlib.util
from io import StringIO
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
APP_DIR = ROOT / "gradio_app"


def load(name):
    spec = importlib.util.spec_from_file_location(f"app_{name}", APP_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


inference = load("inference")
analysis = load("analysis")
tracks = load("tracks")

GENOME = {"chr1": "ACGT" * 25}  # 100 bp; pyfaidx-like: `in` and [chrom][start:end]


class SequenceTest(unittest.TestCase):
    def test_ref_mismatch_is_an_error_not_a_warning(self):
        with redirect_stdout(StringIO()), self.assertRaisesRegex(ValueError, "REF mismatch"):
            inference.get_genomic_sequence(GENOME, "chr1", 50, "G", "T", context_len=20)

    def test_matching_ref_builds_alt_window(self):
        # 1-based 50 is 0-based 49 -> "C" in ACGT repeats
        ref_seq, alt_seq, center = inference.get_genomic_sequence(GENOME, "chr1", 50, "C", "T", context_len=20)
        self.assertEqual((ref_seq[center], alt_seq[center], center), ("C", "T", 10))

    def test_empty_slice_from_truncated_contig_is_none(self):
        self.assertIsNone(inference._fetch_sequence_from_local({"chr15": "ACGT"}, "chr15", 80_000_000, 80_000_100))


class BaselineTest(unittest.TestCase):
    def test_indel_uses_pooled_benign_background(self):
        analysis._MAGI_BASELINE_CACHE = None
        baseline = analysis.load_magi_baseline()
        # pooled benign indel moments from clinvar_indel_deltas.parquet (first block of the CSV)
        row = pd.Series({"ref": "AG", "alt": "TC", "D_BED_protein_coding_gene": -0.000676 + 0.020592})
        z_sum = analysis.compute_global_z_sum_log(row, baseline, variant_type="indel")
        self.assertAlmostEqual(z_sum, math.log(2), places=3)


def fake_profiles(chrom, pos, ref, alt):
    length = 40
    return {
        "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
        "variant_center": 20, "input_len": length,
        "bed_names": ["exon"], "bigwig_names": [],
        "bed_ref": np.full((length, 1), 0.2), "bed_alt": np.full((length, 1), 0.6),
        "bed_track_len": length, "bed_track_start": 0,
        "bw_ref": None, "bw_alt": None,
    }


RANKED = [{"track_id": "exon", "track_type": "BED", "display_name": "exon", "delta": 0.4}]


class RegionPlotTest(unittest.TestCase):
    def test_plot_uses_given_profiles_not_module_global(self):
        inference._LAST_TRACK_PROFILES = fake_profiles("chr17", 43092418, "T", "C")
        mine = fake_profiles("chr7", 117559590, "ATCT", "A")
        fig = tracks.generate_region_tracks_plot(ranked_tracks=RANKED, visible_radius_bp=10, profiles=mine)
        self.assertIn("chr7:117,559,590 ATCT>A", fig.layout.title.text)
        # REF, increase, REF base, decrease, ALT; ALT carries the variant's profile.
        self.assertEqual(len(fig.data), 5)
        self.assertAlmostEqual(float(fig.data[4].y[0]), 0.6, places=5)

    def test_bar_chart_splits_increases_and_decreases(self):
        ranked = [{"display_name": "brain | RNA-seq", "delta": d, "track_type": "BigWig", "ref_val": 0.5, "alt_val": 0.5 + d}
                  for d in (-0.3, 0.2, -0.1)]
        fig = analysis.make_fingerprint_plot(ranked)
        self.assertEqual(list(fig.data[0].x), [0.2])  # increases panel
        self.assertEqual(list(fig.data[1].x), [-0.3])  # decreases panel: one bar for the shared label
        self.assertEqual(list(fig.data[1].hovertext), ["brain | RNA-seq (2 tracks)"])


@unittest.skipUnless(importlib.util.find_spec("matplotlib"), "matplotlib draws the paper panels")
class PaperPanelPlotTest(unittest.TestCase):
    """The arguments the two paper figure scripts pass."""

    def test_both_figure_scripts_can_draw_their_plots(self):
        spec = importlib.util.spec_from_file_location("app_panels_mpl", ROOT / "paper_figures/app_panels_mpl.py")
        panels = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(panels)
        self.addCleanup(panels.plt.close, "all")
        profiles = fake_profiles("chr7", 117559590, "ATCT", "A")
        bars = panels.make_fingerprint_plot(RANKED, top_k=15, figsize=(11, 6.5))
        self.assertEqual(len(bars.axes[0].patches), len(RANKED))
        for kwargs in ({"max_ranked_tracks": 10, "visible_radius_bp": 1000}, {"figsize_x": 14.0, "row_height": 1.6}):
            region = panels.generate_region_tracks_plot(ranked_tracks=RANKED, profiles=profiles, **kwargs)
            self.assertEqual(len(region.axes), len(RANKED))


if __name__ == "__main__":
    unittest.main()


class SlimProfilesTest(unittest.TestCase):
    def test_bigwig_profile_slice_preserves_the_named_channels(self):
        import torch

        row = {"chrom": "chr1", "pos": 50, "ref": "C", "alt": "T"}
        ref = torch.arange(24, dtype=torch.float32).reshape(1, 6, 4) / 24
        alt = ref + 0.1
        inference._cache_track_profiles(
            row, 3, 6, [], ["a", "b", "c", "d"], [0, 1, 2, 3],
            None, None, ref, alt, profile_indices=[3, 1],
        )
        profiles = inference._LAST_TRACK_PROFILES
        self.assertEqual(profiles["bigwig_names"], ["d", "b"])
        np.testing.assert_allclose(profiles["bw_ref"], ref.sigmoid()[0, :, [3, 1]])
        np.testing.assert_allclose(profiles["bw_alt"], alt.sigmoid()[0, :, [3, 1]])

    def test_slim_keeps_only_ranked_tracks_and_plots_the_same(self):
        full = fake_profiles("chr7", 117559590, "ATCT", "A")
        full["bed_names"] = ["exon", "intron", "ORF"]
        full["bed_ref"] = np.tile([0.1, 0.2, 0.3], (40, 1))
        full["bed_alt"] = np.tile([0.5, 0.6, 0.7], (40, 1))
        ranked = [{"track_id": "ORF", "track_type": "BED", "display_name": "ORF", "delta": 0.4}]
        slim = tracks.slim_profiles(full, ranked)
        self.assertEqual(slim["bed_names"], ["ORF"])
        self.assertEqual(slim["bed_ref"].shape, (40, 1))
        self.assertEqual(float(slim["bed_alt"][0, 0]), 0.7)
        fig = tracks.generate_region_tracks_plot(ranked_tracks=ranked, visible_radius_bp=10, profiles=slim)
        self.assertIn("chr7:117,559,590 ATCT>A", fig.layout.title.text)


class BatchInputTest(unittest.TestCase):
    def rows(self, text):
        return analysis.read_variants(None, text).values.tolist()

    def test_csv_with_header_and_pasted_lines_without_one(self):
        expected = [["chr17", "7675088", "C", "T"]]
        self.assertEqual(self.rows("chrom,pos,ref,alt\nchr17,7675088,C,T\n"), expected)
        self.assertEqual(self.rows("chr17 7675088 C T"), expected)

    def test_vcf_uses_named_columns_and_splits_multiallelic_alt(self):
        vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\nchr1\t100\trs1\tA\tG,T\t50\n"
        self.assertEqual(self.rows(vcf), [["chr1", "100", "A", "G"], ["chr1", "100", "A", "T"]])

    def test_missing_columns_are_an_error(self):
        with self.assertRaises(ValueError):
            analysis.read_variants(None, "chr1,100,A")

    def test_unscored_rows_get_no_mechanism_in_the_summary(self):
        df = pd.DataFrame({"chrom": ["1", "1"], "pos": [1, 2], "ref": ["A", "A"], "alt": ["G", "G"],
                           "NT_Mechanism": ["SPLICE", "UNCERTAIN_SIGNIFICANCE"],
                           "NT_Trigger": ["x", ""], "NT_Scored": [True, False]})
        out = analysis.format_summary_table(df)
        self.assertEqual(out["Mechanism"].tolist(), ["SPLICE", ""])
        self.assertEqual(out["Variant"].tolist(), ["1:1 A>G", "1:2 A>G"])

    def test_header_in_any_order_with_aliases_and_excel_bom(self):
        import tempfile
        with tempfile.NamedTemporaryFile("w", suffix=".csv", encoding="utf-8-sig", delete=False) as f:
            f.write("POS,CHR,Ref,Alt\n7675088,chr17,C,T\n")
        self.assertEqual(analysis.read_variants(f.name, None)[["chrom", "pos"]].values.tolist(), [["chr17", "7675088"]])


class ChromosomeNameTest(unittest.TestCase):
    def test_human_names_become_hg38_names(self):
        for given, expected in (("17", "chr17"), ("chr17", "chr17"), ("Chr17", "chr17"), ("chrx", "chrX"), ("MT", "chrM"), ("chrM", "chrM")):
            self.assertEqual(inference._normalize_ucsc_chrom(given), expected)

    def test_failed_fetch_is_retried(self):
        calls = []
        fetch = inference._cache_hits(lambda x: calls.append(x) or (None if len(calls) == 1 else "ACGT"))
        self.assertIsNone(fetch(1))
        self.assertEqual(fetch(1), "ACGT")
        self.assertEqual(fetch(1), "ACGT")
        self.assertEqual(len(calls), 2)


class ImpactScoreTest(unittest.TestCase):
    def test_top_k_mean_skips_tracks_a_row_does_not_have(self):
        df = pd.DataFrame({"D_BW_a": [0.4, np.nan, np.nan], "D_BW_b": [np.nan, -0.2, np.nan], "D_BW_c": [0.1, 0.1, np.nan]})
        out = analysis._top_k_mean(df, 1)
        self.assertEqual(out[:2].tolist(), [0.4, 0.2])
        self.assertTrue(np.isnan(out[2]))

    def test_header_with_spaces_after_commas(self):
        self.assertEqual(analysis.read_variants(None, "chrom, pos, ref, alt\nchr1, 69511, A, G").values.tolist(), [["chr1", "69511", "A", "G"]])


class KaryotypeTest(unittest.TestCase):
    def test_ensembl_chromosomes_sorted_and_failures_retried(self):
        reply = mock.Mock(json=lambda: {"karyotype": ["X", "10", "2", "MT", "1"]}, raise_for_status=lambda: None)
        with mock.patch.object(inference.requests, "get", side_effect=[OSError("down"), reply]) as get:
            self.assertIsNone(inference.fetch_karyotype("mouse"))
            self.assertEqual(inference.fetch_karyotype("mouse"), ["1", "2", "10", "MT", "X"])
            self.assertEqual(inference.fetch_karyotype("mouse"), ["1", "2", "10", "MT", "X"])
            self.assertEqual(get.call_count, 2)

    def test_header_only_batch_is_a_clear_error(self):
        with self.assertRaisesRegex(ValueError, "No variants"):
            analysis.read_variants(None, "chrom,pos,ref,alt\n")


class ScoredThisSessionTest(unittest.TestCase):
    """The app with no model: loading is skipped and the model call is faked."""

    @classmethod
    def setUpClass(cls):
        # The repo root has its own inference.py and analysis.py: set aside any already imported.
        local = [path.stem for path in APP_DIR.glob("*.py")]
        shadowed = {name: sys.modules.pop(name) for name in local if name in sys.modules}
        sys.path.insert(0, str(APP_DIR))
        try:
            app_inference = importlib.import_module("inference")
            # Importing app loads NTv3 (on the GPU if one is visible) unless this is patched.
            with redirect_stdout(StringIO()), mock.patch.object(app_inference, "load_model_and_resources"):
                cls.app = importlib.import_module("app")
            assert cls.app._MODEL_CACHE["model"] is None, "a unit test must not load the model"
        finally:
            sys.path.remove(str(APP_DIR))
            for name in local:
                sys.modules.pop(name, None)
            sys.modules.update(shadowed)

    def setUp(self):
        self.calls, self.fetch_error = [], ""

        def fake_model(df, **_):
            self.calls += df["pos"].tolist()
            out = df.assign(D_BED_exon=df["pos"] / 1e7, REF_BED_exon=0.5, indel_size=0)
            return out.assign(fetch_error=self.fetch_error) if self.fetch_error else out

        outputs = tempfile.TemporaryDirectory()
        self.addCleanup(outputs.cleanup)
        for patcher in (
            mock.patch.object(self.app, "OUTPUT_DIR", Path(outputs.name)),
            mock.patch.object(self.app, "predict_variants", fake_model),
            mock.patch.dict(self.app._MODEL_CACHE, {"bed_names": ["exon"]}),  # set by model loading
        ):
            patcher.start()
            self.addCleanup(patcher.stop)

    def batch(self, *positions, species="human", chrom="chr1"):
        text = "".join(f"{chrom},{pos},A,G\n" for pos in positions)
        with redirect_stdout(StringIO()):
            preview, files = self.app.predict_batch(species, None, text)
        self.assertIsNotNone(files, preview.to_dict("records"))
        return pd.read_csv(files[1])

    def test_the_region_view_is_hidden_when_there_is_no_track_profile(self):
        with redirect_stdout(StringIO()):
            out = self.app.predict_single_variant_ui("human", "chr1", 9001, "A", "G")
        self.assertIsNone(out[4])  # region plot
        self.assertFalse(out[-1]["visible"])

    def test_the_track_table_is_plain_escaped_html(self):
        html = self.app._html_table(pd.DataFrame({"Track": ["<b>brain</b> | RNA-seq"], "Δ": ["+0.1000"]}))
        self.assertIn("<th>Track</th>", html)
        self.assertIn("&lt;b&gt;brain&lt;/b&gt; | RNA-seq", html)
        self.assertNotIn("<b>", html)

    def test_a_scored_variant_is_not_run_again_in_another_batch(self):
        first = self.batch(1001)
        second = self.batch(1001, 1002)
        self.assertEqual(self.calls, [1001, 1002])
        self.assertEqual(second["D_BED_exon"].tolist(), [0.0001001, 0.0001002])
        self.assertEqual(second["Global_z_sum_log"][0], first["Global_z_sum_log"][0])

    def test_scored_variants_do_not_count_toward_the_limit(self):
        self.batch(*range(2001, 2011))
        self.assertEqual(len(self.batch(*range(2001, 2012))), 11)

    def test_a_single_variant_result_is_reused_by_batch_across_chromosome_spellings(self):
        with redirect_stdout(StringIO()):
            self.app._cached_inference("human", "1", 3001, "A", "G")
        self.batch(3001)
        self.assertEqual(self.calls, [3001])

    def test_failed_fetches_are_retried(self):
        self.fetch_error = "Ensembl did not answer"
        self.batch(4001)
        self.fetch_error = ""
        self.batch(4001, 4002)
        self.assertEqual(self.calls, [4001, 4001, 4002])

    def test_a_reused_result_keeps_the_chromosome_spelling_of_this_batch(self):
        self.batch(6001, species="felis_catus", chrom="chrC1")
        self.assertEqual(self.batch(6001, species="felis_catus", chrom="C1")["chrom"].tolist(), ["C1"])

    def test_repeated_lines_run_once_and_count_once(self):
        out = self.batch(*[7001] * 11, 7002)
        self.assertEqual(self.calls, [7001, 7002])
        self.assertEqual(out["pos"].tolist(), [7001] * 11 + [7002])

    def test_a_full_store_drops_the_oldest_result(self):
        with mock.patch.object(self.app, "_SCORED_MAX", 2), mock.patch.dict(self.app._SCORED, clear=True):
            for pos in (8001, 8002, 8003):
                self.batch(pos)
            self.batch(8003, 8002, 8001)
        self.assertEqual(self.calls, [8001, 8002, 8003, 8001])

    def test_species_do_not_share_results(self):
        self.batch(5001, chrom="1")
        self.batch(5001, species="felis_catus", chrom="1")
        self.assertEqual(self.calls, [5001, 5001])


class IndelAlignmentTest(unittest.TestCase):
    def test_deletion_alt_is_compared_with_the_same_reference_base(self):
        # Reference slots 0..9, variant at 3, ATCT>A deletes slots 4-6; ALT slot 4 holds reference slot 7.
        alt = np.arange(10, dtype=np.float32)
        out = tracks._align_alt(alt, 0, 3, 4, 1)
        self.assertEqual(out[3], 3)
        self.assertTrue(np.isnan(out[4:7]).all())
        self.assertEqual(out[7], 4)
        self.assertEqual(out[9], 6)

    def test_insertion_skips_the_inserted_letter(self):
        alt = np.arange(10, dtype=np.float32)  # C>CA at slot 3: ALT slot 4 is the inserted A
        out = tracks._align_alt(alt, 0, 3, 1, 2)
        self.assertEqual(out[3], 3)
        self.assertEqual(out[4], 5)

    def test_bed_tracks_survive_slimming_when_bigwig_fills_the_top(self):
        ranked = [{"track_id": f"bw{i}", "track_type": "BigWig"} for i in range(3)] + [{"track_id": "exon", "track_type": "BED"}]
        self.assertEqual([t["track_id"] for t in tracks.plotted_tracks(ranked, 2)], ["bw0", "bw1", "exon"])

    def test_tracks_sharing_a_name_become_one_bar_with_a_count(self):
        ranked = [{"display_name": "heart | DNase-seq", "delta": d, "track_type": "BigWig", "track_id": f"E{i}"}
                  for i, d in enumerate((0.05, 0.04, 0.03))] + [{"display_name": "ORF", "delta": 0.02, "track_type": "BED", "track_id": "ORF"}]
        fig = analysis.make_fingerprint_plot(ranked)
        self.assertEqual(list(fig.data[0].hovertext), ["heart | DNase-seq (3 tracks)", "ORF"])
        self.assertEqual(list(fig.data[0].x), [0.05, 0.02])
