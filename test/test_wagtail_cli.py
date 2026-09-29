#!/usr/bin/env python3
"""
Unit tests for wagtail.py argument parsing (v1.2 refactor).

Covers parse_options() / _pop_archive_intermediate() / Options.config_overrides:
  - --amplicon canonicalisation + marker restriction
  - the hyphenated --archive-result / --archive-intermediate / --archive-all flags
  - leftover args forwarded to Snakemake
  - --config override assembly

wagtail.py is loaded directly from its file path so this never picks up an
unrelated installed `wagtail` package.
"""

import importlib.util
import os
import sys
import unittest

_ROOT = os.path.join(os.path.dirname(os.path.realpath(__file__)), "..")
_spec = importlib.util.spec_from_file_location(
    "wagtail_cli", os.path.join(_ROOT, "wagtail.py"))
wagtail = importlib.util.module_from_spec(_spec)
# Register before exec_module: @dataclass resolves cls.__module__ via
# sys.modules, which would be None for an unregistered importlib module.
sys.modules[_spec.name] = wagtail
_spec.loader.exec_module(wagtail)


class TestAmplicon(unittest.TestCase):

    def test_amplicon_restricts_markers_and_forwards_rest(self):
        opts = wagtail.parse_options(["--amplicon", "ITS", "-c", "8"])
        self.assertEqual(opts.amplicon, "ITS")
        self.assertEqual(opts.active_markers, ["ITS"])
        self.assertEqual(opts.snakemake_args, ["-c", "8"])

    def test_amplicon_is_canonicalised_to_upper(self):
        self.assertEqual(wagtail.parse_options(["--amplicon", "its"]).amplicon, "ITS")

    def test_no_amplicon_means_all_markers(self):
        opts = wagtail.parse_options(["-c", "4"])
        self.assertIsNone(opts.amplicon)
        self.assertEqual(opts.active_markers, wagtail.MARKERS)

    def test_invalid_amplicon_exits(self):
        with self.assertRaises(SystemExit):
            wagtail.parse_options(["--amplicon", "XYZ"])


class TestArchiveFlags(unittest.TestCase):

    def test_result_and_all_flags(self):
        opts = wagtail.parse_options(["--archive-result", "--archive-all"])
        self.assertTrue(opts.archive_result)
        self.assertTrue(opts.archive_all)
        self.assertEqual(opts.snakemake_args, [])

    def test_intermediate_all(self):
        opts = wagtail.parse_options(["--archive-intermediate", "all"])
        self.assertEqual(opts.archive_intermediate, "all")

    def test_intermediate_space_separated_list_is_sorted_unique(self):
        opts = wagtail.parse_options(["--archive-intermediate", "3", "1", "5"])
        self.assertEqual(opts.archive_intermediate, "1,3,5")

    def test_intermediate_comma_separated_list(self):
        opts = wagtail.parse_options(["--archive-intermediate", "2,4"])
        self.assertEqual(opts.archive_intermediate, "2,4")

    def test_intermediate_stops_at_next_flag(self):
        opts = wagtail.parse_options(["--archive-intermediate", "1", "2", "-c", "8"])
        self.assertEqual(opts.archive_intermediate, "1,2")
        self.assertEqual(opts.snakemake_args, ["-c", "8"])

    def test_intermediate_out_of_range_exits(self):
        with self.assertRaises(SystemExit):
            wagtail.parse_options(["--archive-intermediate", "9"])

    def test_intermediate_missing_value_exits(self):
        with self.assertRaises(SystemExit):
            wagtail.parse_options(["--archive-intermediate"])


class TestConfigOverrides(unittest.TestCase):

    def test_single_config_block_with_all_overrides(self):
        opts = wagtail.parse_options(
            ["--amplicon", "16S", "--archive-result", "--archive-intermediate", "1,2"])
        overrides = opts.config_overrides()
        self.assertEqual(overrides[0], "--config")
        self.assertIn("amplicon=16S", overrides)
        self.assertIn("archive_result=true", overrides)          # config key stays underscore
        self.assertIn("archive_intermediate=1,2", overrides)

    def test_no_overrides_is_empty(self):
        opts = wagtail.parse_options(["-c", "4"])
        self.assertEqual(opts.config_overrides(), [])


class TestResumeFlags(unittest.TestCase):
    """A resume READS --from-run and WRITES run_name; both are mandatory-ish and
    must differ, or Snakemake finds the original results up to date and does
    nothing. These checks live in main(), so run_pipeline is stubbed out to
    capture the forwarded args instead of launching Snakemake."""

    RESUME = ["--resume", "--amplicon", "16S", "--from-run", "zymo"]

    def setUp(self):
        self._real_run = wagtail.run_pipeline
        self.calls = []
        wagtail.run_pipeline = lambda args, **kw: self.calls.append((args, kw))

    def tearDown(self):
        wagtail.run_pipeline = self._real_run

    def test_resume_without_amplicon_exits(self):
        with self.assertRaises(SystemExit):
            wagtail.main(["--resume", "--from-run", "zymo", "-c", "4"])
        self.assertEqual(self.calls, [])

    def test_resume_without_from_run_exits(self):
        with self.assertRaises(SystemExit):
            wagtail.main(["--resume", "--amplicon", "16S", "-c", "4"])
        self.assertEqual(self.calls, [])

    def test_from_run_without_resume_exits(self):
        with self.assertRaises(SystemExit):
            wagtail.main(["--from-run", "zymo", "--amplicon", "16S"])
        self.assertEqual(self.calls, [])

    def test_from_run_equal_to_run_name_exits(self):
        # The exact collision that made a resume report "nothing to be done".
        with self.assertRaises(SystemExit):
            wagtail.main(["--resume", "--amplicon", "16S",
                          "--from-run", "zymo", "--run-name", "zymo"])
        self.assertEqual(self.calls, [])

    def test_resume_forwards_source_run_and_amplicon(self):
        wagtail.main(self.RESUME + ["-c", "4"])
        (args, kw), = self.calls
        self.assertTrue(kw["use_resume"])
        self.assertIn("amplicon=16S", args)
        self.assertIn("source_run=zymo", args)
        # Unrecognised flags pass through untouched, ahead of the --config block.
        self.assertEqual(args[:2], ["-c", "4"])
        self.assertIn("--config", args)

    def test_run_name_is_forwarded_as_a_config_override(self):
        wagtail.main(self.RESUME + ["--run-name", "zymo_gg2"])
        (args, _), = self.calls
        self.assertIn("run_name=zymo_gg2", args)
        self.assertIn("source_run=zymo", args)

    def test_run_name_works_without_resume(self):
        # It is a general override, not a resume-only flag.
        wagtail.main(["--run-name", "rerun_1", "-c", "2"])
        (args, kw), = self.calls
        self.assertFalse(kw["use_resume"])
        self.assertIn("run_name=rerun_1", args)

    def test_previous_metadata_without_resume_exits(self):
        with self.assertRaises(SystemExit):
            wagtail.main(["--previous-metadata", __file__, "--amplicon", "16S"])

    def test_previous_metadata_missing_file_exits(self):
        with self.assertRaises(SystemExit):
            wagtail.main(self.RESUME + ["--previous-metadata", "/no/such/file.tsv"])

    def test_previous_metadata_is_forwarded_absolute(self):
        # Any existing file will do; this test module itself is convenient.
        rel = os.path.relpath(__file__)
        wagtail.main(self.RESUME + ["--previous-metadata", rel])
        (args, _), = self.calls
        self.assertIn(f"previous_metadata={os.path.abspath(__file__)}", args)

    def test_previous_metadata_is_omitted_when_not_given(self):
        # The .smk defaults it from the source run; nothing is forwarded here.
        wagtail.main(self.RESUME)
        (args, _), = self.calls
        self.assertNotIn("previous_metadata", " ".join(args))


class TestDeleteStageFourFlag(unittest.TestCase):
    """--delete-4 opts out of keeping 4_qiime/; it is a normal-run flag."""

    def setUp(self):
        self._real_run = wagtail.run_pipeline
        self.calls = []
        wagtail.run_pipeline = lambda args, **kw: self.calls.append((args, kw))

    def tearDown(self):
        wagtail.run_pipeline = self._real_run

    def test_delete_4_forwarded_on_a_normal_run(self):
        wagtail.main(["--delete-4", "-c", "4"])
        (args, _), = self.calls
        self.assertIn("delete_4=true", args)

    def test_default_run_keeps_stage_four(self):
        wagtail.main(["-c", "4"])
        (args, _), = self.calls
        self.assertNotIn("delete_4=true", args)

    def test_delete_4_with_resume_exits(self):
        # A resume never writes 4_qiime/ into its own run directory.
        with self.assertRaises(SystemExit):
            wagtail.main(["--resume", "--amplicon", "16S",
                          "--from-run", "zymo", "--delete-4"])
        self.assertEqual(self.calls, [])


class TestSnakefileSelection(unittest.TestCase):
    """_select_snakefile lost its use_gg2 argument in v1.2.2 (gg2 variant removed)."""

    def test_default_is_the_main_snakefile(self):
        self.assertEqual(wagtail._select_snakefile(False), wagtail.SMK_FILE)

    def test_resume_selects_the_resume_snakefile(self):
        self.assertEqual(wagtail._select_snakefile(True), wagtail.SMK_RESUME)

    def test_no_gg2_snakefile_constant_remains(self):
        self.assertFalse(hasattr(wagtail, "SMK_GG2"))

    def test_both_snakefiles_exist_on_disk(self):
        for path in (wagtail.SMK_FILE, wagtail.SMK_RESUME):
            with self.subTest(path=path):
                self.assertTrue(os.path.isfile(path), f"missing Snakefile: {path}")

    def test_gg2_snakefile_is_gone_from_disk(self):
        self.assertFalse(
            os.path.isfile(os.path.join(wagtail.SMK_DIR, "wagtail_gg2.smk")),
            "wagtail_gg2.smk should have been removed in v1.2.2")


class TestMiscFlags(unittest.TestCase):

    def test_gg2_flag_and_aliases_are_rejected(self):
        # Removed in v1.2.2 — must exit with a migration message, not be
        # forwarded to Snakemake as an unrecognised argument.
        for flag in ("--gg2", "--greengenes", "--greengenes2", "--green_genes"):
            with self.subTest(flag=flag), self.assertRaises(SystemExit):
                wagtail.main([flag, "-c", "4"])

    def test_db_dir_override_consumed(self):
        opts = wagtail.parse_options(["--db-dir", "/custom/db", "-c", "2"])
        self.assertEqual(opts.db_dir, "/custom/db")
        self.assertEqual(opts.snakemake_args, ["-c", "2"])

    def test_check_and_list_db_flags(self):
        self.assertTrue(wagtail.parse_options(["--check-db"]).check_db)
        self.assertTrue(wagtail.parse_options(["--list-db"]).list_db)


if __name__ == "__main__":
    unittest.main()
