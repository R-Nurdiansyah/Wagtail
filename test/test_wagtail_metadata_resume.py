#!/usr/bin/env python3
"""
Unit tests for bin/wagtail_metadata_resume.py (the --resume metadata step).

Covers build_metadata():
  - no previous metadata  → output is the mappy file as-is
  - previous metadata     → QC/deblur columns recovered, mappy columns replaced
  - sample absent         → full previous schema kept with nulls (rectangular)
  - duplicate sample rows → first row used
  - missing 'sample-id'   → ValueError
"""

import os
import sys
import tempfile
import unittest

import polars as pl

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)), '..')] + sys.path
data_dir = os.path.join(os.path.dirname(os.path.realpath(__file__)), 'test_data')

from bin.wagtail_metadata_resume import build_metadata, KEY

MAPPY = os.path.join(data_dir, 'mappy_metadata.tsv')     # ERR4994169, old-db mapping stats
SAMPLE = 'ERR4994169'

# A vanilla-run full_metadata.tsv: qc ⋈ deblur ⋈ mappy. Mapping numbers here are
# deliberately DIFFERENT from mappy_metadata.tsv so replacement is observable.
PREVIOUS_ROWS = [
    {KEY: SAMPLE,     'total-input-reads': 1000, 'total-retained-reads': 900,
     'retained-reads-percentage': 90.0, 'reads-raw': 900, 'reads-deblur': 400,
     'total reads': 999, 'mapped reads': 1, 'unmapped reads': 998,
     'mapping percentage': 0.1, 'average mapq': 0.0},
    {KEY: 'OTHER001', 'total-input-reads': 500, 'total-retained-reads': 450,
     'retained-reads-percentage': 90.0, 'reads-raw': 450, 'reads-deblur': 200,
     'total reads': 200, 'mapped reads': 150, 'unmapped reads': 50,
     'mapping percentage': 75.0, 'average mapq': 10.0},
]


class TestBuildMetadata(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.previous = os.path.join(self.tmp.name, 'old_full_metadata.tsv')
        pl.DataFrame(PREVIOUS_ROWS).write_csv(self.previous, separator='\t')
        self.mappy = pl.read_csv(MAPPY, separator='\t')

    def tearDown(self):
        self.tmp.cleanup()

    def test_no_previous_is_mappy_only(self):
        out = build_metadata(MAPPY, SAMPLE, None)
        self.assertEqual(out.columns, self.mappy.columns)
        self.assertEqual(out.height, 1)
        self.assertEqual(out[KEY][0], SAMPLE)

    def test_previous_recovers_qc_deblur_and_replaces_mappy(self):
        out = build_metadata(MAPPY, SAMPLE, self.previous)
        self.assertEqual(out.height, 1)
        # QC/deblur columns come from the previous run
        self.assertEqual(out['total-input-reads'][0], 1000)
        self.assertEqual(out['reads-deblur'][0], 400)
        # mappy columns come from the NEW mappy file, not the previous row
        self.assertEqual(out['total reads'][0], self.mappy['total reads'][0])
        self.assertEqual(out['mapped reads'][0], 328)
        self.assertNotEqual(out['mapped reads'][0], 1)
        # no duplicated / suffixed columns from the join
        self.assertFalse(any(c.endswith('_right') for c in out.columns))
        self.assertEqual(len(out.columns), len(set(out.columns)))

    def test_sample_absent_keeps_full_schema_with_nulls(self):
        with_row = build_metadata(MAPPY, SAMPLE, self.previous)
        mappy_only_sample = 'NOTINPREVIOUS'
        mappy_path = os.path.join(self.tmp.name, 'mappy_other.tsv')
        self.mappy.with_columns(pl.lit(mappy_only_sample).alias(KEY)) \
                  .write_csv(mappy_path, separator='\t')
        out = build_metadata(mappy_path, mappy_only_sample, self.previous)
        # Same columns, same order → cleanup's header+bodies concat stays aligned
        self.assertEqual(out.columns, with_row.columns)
        self.assertEqual(out[KEY][0], mappy_only_sample)
        self.assertIsNone(out['total-input-reads'][0])
        self.assertEqual(out['mapped reads'][0], 328)

    def test_duplicate_rows_use_first(self):
        dup = pl.DataFrame(PREVIOUS_ROWS + [dict(PREVIOUS_ROWS[0], **{'reads-deblur': 12345})])
        dup_path = os.path.join(self.tmp.name, 'dup.tsv')
        dup.write_csv(dup_path, separator='\t')
        out = build_metadata(MAPPY, SAMPLE, dup_path)
        self.assertEqual(out.height, 1)
        self.assertEqual(out['reads-deblur'][0], 400)

    def test_missing_key_column_raises(self):
        bad = os.path.join(self.tmp.name, 'bad.tsv')
        self.mappy.rename({KEY: 'sample'}).write_csv(bad, separator='\t')
        with self.assertRaises(ValueError):
            build_metadata(bad, SAMPLE, None)


if __name__ == '__main__':
    unittest.main()
