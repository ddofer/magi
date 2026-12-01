"""Changed-allele annotation agrees with exhaustive point annotation on both paths."""

import importlib.util
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'clinvar_pipeline'))
from clinvar import region_annotation as pipeline
from gradio_app import annotation as app
from gradio_app.annotation import (
    annotate_alleles, annotation_positions, build_region_boundaries,
)


def resources():
    rows = []
    for offset, strand, tid in [(0, '+', 'plus'), (200, '-', 'minus')]:
        for feature, start, end in [('gene', 100, 199), ('mRNA', 100, 199),
                                    ('exon', 100, 119), ('exon', 160, 199),
                                    ('CDS', 105, 119), ('CDS', 160, 194)]:
            rows.append(dict(Chromosome='chr1', Feature=feature,
                             Start=start + offset, End=end + offset,
                             ID=f'rna-{tid}' if feature == 'mRNA' else feature,
                             Parent=f'rna-{tid}', transcript_id=tid,
                             Strand=strand, gene=tid))
    for feature, start, end in [('lncRNA', 210, 240), ('exon', 210, 220), ('exon', 230, 240)]:
        rows.append(dict(Chromosome='chr1', Feature=feature, Start=start, End=end,
                         ID='rna-nc' if feature == 'lncRNA' else feature,
                         Parent='rna-nc', transcript_id='nc', Strand='+', gene='nc'))
    promoter = pd.DataFrame([
        dict(Chromosome='chr1', Feature='mRNA', Promoter_Start=80, Promoter_End=99,
             transcript_id='plus'),
        dict(Chromosome='chrP', Feature='mRNA', Promoter_Start=10, Promoter_End=20,
             transcript_id='promoter_only'),
    ])
    return pd.DataFrame(rows), promoter


class RegionAnnotationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mane, cls.promoter = resources()
        cls.lookups = pipeline.preprocess(cls.mane, cls.promoter)
        cls.boundaries = build_region_boundaries(*cls.lookups[:2])

    def annotated(self, pos, ref, alt):
        return annotate_alleles('chr1', pos, ref, alt, self.lookups,
                               self.boundaries, pipeline.annotate_variant)[0]

    def test_deletion_excludes_unchanged_coding_anchor(self):
        result = self.annotated(119, 'AA', 'A')
        self.assertEqual(result['coding_sequence'], 0)
        self.assertEqual(result['mRNA_intron'], 1)
        self.assertEqual(result['mRNA_splice'], 1)

    def test_spanning_deletion_unions_coding_splice_and_intron(self):
        result = self.annotated(118, 'A' * 45, 'A')
        for flag in ['coding_sequence', 'mRNA_splice', 'mRNA_intron']:
            self.assertEqual(result[flag], 1, flag)

    def test_prefix_and_suffix_are_trimmed(self):
        result = self.annotated(104, 'ACG', 'AG')
        self.assertEqual(result['start_codon'], 1)
        self.assertEqual(result['five_prime_UTR'], 0)

    def test_insertions_use_both_flanks_including_right_anchored(self):
        for pos, ref, alt in [(99, 'A', 'AT'), (100, 'A', 'TA')]:
            result = self.annotated(pos, ref, alt)
            self.assertEqual(result['mRNA_promoter'], 1)
            self.assertEqual(result['five_prime_UTR'], 1)
        self.assertEqual(annotation_positions(1, 'A', 'TA', ()), [1])

    def test_transition_sampling_matches_every_base_both_engines(self):
        for engine in [pipeline, app]:
            lookups = engine.preprocess(self.mane, self.promoter)
            boundaries = build_region_boundaries(*lookups[:2])
            for start, end in [(70, 250), (101, 198), (301, 398), (110, 111), (120, 159)]:
                expected = {name: 0 for name in engine.ANNOTATION_COLUMNS}
                tx, ptx = set(), set()
                for pos in range(start, end + 1):
                    flags, tids, ptids = engine.annotate_variant('chr1', pos, *lookups)
                    expected = {name: expected[name] | flags[name] for name in expected}
                    tx.update(tids)
                    ptx.update(ptids)
                if any(value for name, value in expected.items() if name != 'other'):
                    expected['other'] = 0
                actual = annotate_alleles('chr1', start - 1, 'A' * (end - start + 2),
                                          'A', lookups, boundaries, engine.annotate_variant)
                self.assertEqual(actual, (expected, tx, ptx), (engine.__name__, start, end))

    def test_both_dataframe_drivers_and_threaded_pipeline(self):
        variants = pd.DataFrame([
            dict(chrom='chr1', pos=119, ref='AA', alt='A'),
            dict(chrom='chr1', pos=99, ref='A', alt='AT'),
            dict(chrom='chr1', pos=105, ref='C', alt='T'),
            dict(chrom='chr1', pos=79, ref='A' * 24, alt='A'),
        ], index=[4, 8, 12, 16])
        expected = pipeline.annotate_clinvar(variants.copy(), self.mane, self.promoter)
        parallel = pipeline.annotate_clinvar(variants.copy(), self.mane, self.promoter,
                                              use_parallel=True, n_workers=2)
        cache = dict(zip(['mane_by_chrom', 'promoter_by_chrom', 'mane_parent_idx'], self.lookups))
        cache['region_boundaries'] = self.boundaries
        with patch.dict(app._MANE_CACHE, cache):
            actual = app.annotate_dataframe(variants)
            coordinate_only = app.annotate_dataframe(variants[['chrom', 'pos']])
        pd.testing.assert_frame_equal(actual[expected.columns], expected)
        pd.testing.assert_frame_equal(parallel, expected)
        self.assertEqual(actual.loc[4, 'coding_sequence'], 0)
        self.assertEqual(actual.loc[16, 'gene_name'], 'plus')
        self.assertEqual(coordinate_only.loc[4, 'coding_sequence'], 1)
        self.assertNotIn('region', variants)

    def test_snvs_and_noops_preserve_point_answers(self):
        for pos in range(75, 245):
            expected = pipeline.annotate_variant('chr1', pos, *self.lookups)
            for ref, alt in [('A', 'T'), ('AC', 'AC'), (None, None)]:
                self.assertEqual(annotate_alleles('chr1', pos, ref, alt, self.lookups,
                                                 self.boundaries, pipeline.annotate_variant), expected)

    def test_promoter_only_and_unknown_chromosomes(self):
        for chrom, expected in [('chrP', 'mRNA_promoter'), ('missing', 'other')]:
            flags, _, _ = annotate_alleles(chrom, 9, 'AAA', 'A', self.lookups,
                                           self.boundaries, pipeline.annotate_variant)
            self.assertEqual(flags[expected], 1)

    def test_invalid_or_unpaired_alleles_fail(self):
        for ref, alt in [('', 'A'), ('A', '<DEL>'), ('-', 'A'), (None, 'A'), (float('nan'), 'A')]:
            with self.assertRaises(ValueError):
                annotation_positions(100, ref, alt, ())
        with self.assertRaises(ValueError):
            pipeline.annotate_clinvar(pd.DataFrame([dict(chrom='chr1', pos=100, ref='A')]),
                                      self.mane, self.promoter)

    def test_file_based_import_used_by_figure_generators(self):
        spec = importlib.util.spec_from_file_location(
            'magi_gradio_annotation', ROOT / 'gradio_app/annotation.py')
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self.assertEqual(module.annotation_positions(119, 'AA', 'A', ()), [120])

    def test_long_deletion_cost_depends_on_features_not_base_count(self):
        with patch.object(pipeline, 'annotate_variant', wraps=pipeline.annotate_variant) as point:
            annotate_alleles('chr1', 1, 'A' * 100_000, 'A', self.lookups,
                             self.boundaries, point)
            self.assertLess(point.call_count, 60)


if __name__ == '__main__':
    unittest.main()
