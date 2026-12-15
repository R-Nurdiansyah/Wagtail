#!/usr/bin/env python3
"""
Static invariants for the Snakefiles' stage-4 layout (v1.2.2).

These are text-level guards, not a Snakemake run — they catch the regressions
that a dry-run would only surface once a real run directory exists:

  - qiime_stats' EXPORT target directories must be the parents of its declared
    stats.csv outputs. `qiime tools export` writes into --output-qc/--output-deblur
    (i.e. qc_dir/deblur_dir); if those drift away from final_qc/final_deblur, the
    declared outputs are never created and every sample dies with
    MissingOutputException. This exact drift shipped briefly during the refactor.
  - qc and deblur must export to DIFFERENT directories: the exported file is always
    named stats.csv, so a shared directory means one silently overwrites the other.
  - every `export TMPDIR=` must create the directory it points at (deblur and
    qiime_stats previously relied on `manifest` having made 0_tmp/{sample}/).
  - stage 4 is a single 4_qiime/ tree: the pre-v1.2.2 names must be gone, so
    `--archive-intermediate 4` archives exactly the resume bundle.
  - the resume pipeline reads its two required inputs from 4_qiime/.
"""

import re
import unittest
from pathlib import Path

PIPELINE_DIR = Path(__file__).resolve().parents[1] / "pipeline"
MAIN_SMK = PIPELINE_DIR / "wagtail.smk"
RESUME_SMK = PIPELINE_DIR / "wagtail_resume.smk"
COMMON_SMK = PIPELINE_DIR / "common.smk"   # rules shared by both, via include:

RETIRED_STAGE_NAMES = ("4_rep_seqs_wagtail", "4_table_wagtail")


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def unbrace(text: str) -> str:
    """Collapse f-string escaped braces so a path reads the way it will resolve.

    Paths are written inside f-strings, so a wildcard appears in the SOURCE as
    `{{filename}}`. Searching for the single-brace form against the raw file
    silently never matches.
    """
    return text.replace("{{", "{").replace("}}", "}")


def code_only(text: str) -> str:
    """Drop whole-line comments.

    Changelog headers and inline notes legitimately mention retired paths and the
    old header logic while explaining why they changed; only executable lines and
    rule declarations should be asserted against.
    """
    return "\n".join(l for l in text.splitlines() if not l.lstrip().startswith("#"))


def declared_path(text: str, field: str) -> str:
    """Return the f-string body of `<field> = f"..."` or `<field> = directory(f"...")`."""
    m = re.search(rf'^\s*{re.escape(field)}\s*=\s*(?:directory\()?f"([^"]+)"',
                  text, re.MULTILINE)
    assert m, f"could not find output field {field!r}"
    return m.group(1)


class TestQiimeStatsExportTargets(unittest.TestCase):
    """The bug that shipped mid-refactor: export dir != declared output path."""

    @classmethod
    def setUpClass(cls):
        cls.text = read(MAIN_SMK)

    def test_qc_export_dir_is_parent_of_declared_stats(self):
        qc_dir = declared_path(self.text, "qc_dir")
        final_qc = declared_path(self.text, "final_qc")
        self.assertEqual(final_qc, f"{qc_dir}/stats.csv",
                         "qiime_stats exports into qc_dir but declares final_qc "
                         "elsewhere → MissingOutputException for every sample")

    def test_deblur_export_dir_is_parent_of_declared_stats(self):
        deblur_dir = declared_path(self.text, "deblur_dir")
        final_deblur = declared_path(self.text, "final_deblur")
        self.assertEqual(final_deblur, f"{deblur_dir}/stats.csv",
                         "qiime_stats exports into deblur_dir but declares "
                         "final_deblur elsewhere → MissingOutputException")

    def test_qc_and_deblur_export_to_different_directories(self):
        # `qiime tools export` always writes a file named stats.csv.
        self.assertNotEqual(declared_path(self.text, "qc_dir"),
                            declared_path(self.text, "deblur_dir"),
                            "qc and deblur stats would overwrite each other")

    def test_metadata_creation_reads_the_declared_stats_paths(self):
        # metadata_creation's inputs must be byte-identical to qiime_stats' outputs.
        for field in ("final_qc", "final_deblur"):
            with self.subTest(field=field):
                self.assertEqual(self.text.count(f'"{declared_path(self.text, field)}"'), 2,
                                 f"{field} should appear exactly twice: once as a "
                                 "qiime_stats output, once as a metadata_creation input")


class TestTmpdirIsCreated(unittest.TestCase):
    """Any rule that exports TMPDIR must also create it."""

    def test_every_export_tmpdir_also_mkdirs(self):
        for smk in (MAIN_SMK, RESUME_SMK):
            text = read(smk)
            exports = len(re.findall(r"export TMPDIR=", text))
            guarded = len(re.findall(r"export TMPDIR=\S+;\s*mkdir -p \$TMPDIR", text))
            with self.subTest(snakefile=smk.name):
                self.assertEqual(exports, guarded,
                                 f"{smk.name}: {exports - guarded} rule(s) export "
                                 "TMPDIR without creating it")


class TestFullMetadataHeaderIsDeterministic(unittest.TestCase):
    """cleanup must take the header from the same sorted list that feeds the bodies.

    `find -print -quit` returns whatever the filesystem hands back first, while the
    bodies were concatenated in sorted order — so the header could come from a
    different file than the first data row. The single cleanup rule lives in
    common.smk, shared by both Snakefiles.
    """

    def test_no_snakefile_picks_the_header_with_print_quit(self):
        for smk in (MAIN_SMK, RESUME_SMK, COMMON_SMK):
            with self.subTest(snakefile=smk.name):
                self.assertNotIn(
                    "-print -quit", code_only(read(smk)),
                    f"{smk.name}: header file is chosen nondeterministically")

    def test_cleanup_materialises_the_sorted_list_once(self):
        text = read(COMMON_SMK)
        self.assertIn("meta_list=$(mktemp)", text)
        # header from the first real sample-id line, not a failed sample's file
        self.assertIn('[[ "$hdr" == sample-id* ]] && break', text)
        self.assertIn('rm -f "$meta_list"', text)


class TestSharedRulesLiveInCommon(unittest.TestCase):
    """extract_taxonomy / gather_data / cleanup exist once, in common.smk."""

    SHARED = ("extract_taxonomy", "gather_data", "cleanup")

    def test_both_snakefiles_include_common(self):
        for smk in (MAIN_SMK, RESUME_SMK):
            with self.subTest(snakefile=smk.name):
                self.assertIn('include: "common.smk"', code_only(read(smk)))
                # included rules come first, so rule all must say it is the target
                self.assertIn("default_target: True", code_only(read(smk)))

    def test_shared_rules_are_defined_only_in_common(self):
        for rule in self.SHARED:
            pattern = re.compile(rf"^rule {rule}:", re.MULTILINE)
            with self.subTest(rule=rule):
                self.assertRegex(read(COMMON_SMK), pattern)
                for smk in (MAIN_SMK, RESUME_SMK):
                    self.assertNotRegex(read(smk), pattern,
                                        f"{smk.name} redefines {rule}")

    def test_extract_taxonomy_fails_without_a_taxonomy_reference(self):
        # Running without -r writes database IDs as taxonomy and logs OK.
        code = code_only(read(COMMON_SMK))
        self.assertIn('if [[ -z "$REF" ]]; then', code)
        self.assertNotIn('if [[ -n "$REF" ]]; then', code)


class TestStageFourIsOneTree(unittest.TestCase):

    def test_retired_stage_four_names_are_gone(self):
        for smk in (MAIN_SMK, RESUME_SMK, COMMON_SMK):
            text = read(smk)
            for name in RETIRED_STAGE_NAMES:
                with self.subTest(snakefile=smk.name, name=name):
                    self.assertNotIn(name, code_only(text),
                                     f"{smk.name} still references {name}; stage 4 "
                                     "must be a single 4_qiime/ tree so that "
                                     "--archive-intermediate 4 is exactly the "
                                     "resume bundle")

    def test_vanilla_cleanup_keeps_stage_four(self):
        # 4_qiime/ is the resume bundle: cleanup must delete 1_,2_,3_,5_ but not
        # 4_ unless --delete-4 was passed.
        code = code_only(read(COMMON_SMK))
        self.assertNotIn("rm -rf {params.target}/[1-5]_*", code,
                         "the blanket 1-5 delete also removes 4_qiime/")
        self.assertIn("rm -rf {params.target}/1_* {params.target}/2_* "
                      "{params.target}/3_* {params.target}/5_*", code)
        self.assertIn('if [[ "{params.delete_4}" == "1" ]]; then', code)

    def test_export_all_no_longer_declares_scratch_outputs(self):
        text = read(MAIN_SMK)
        for ref in ("{output.biom}", "{output.table_tsv}", "{output.folder}"):
            with self.subTest(ref=ref):
                self.assertNotIn(ref, text,
                                 "BIOM / converted table are TMPDIR scratch since "
                                 "v1.2.2 and are no longer declared outputs")


class TestResumeReadsStageFour(unittest.TestCase):

    def test_resume_inputs_come_from_4_qiime(self):
        self.assertIn("4_qiime/{filename}/dna-sequences.fasta",
                      unbrace(read(RESUME_SMK)))
        # extract_taxonomy (common.smk) reads the table from QIIME_DIR
        self.assertIn("{QIIME_DIR}/{filename}/{filename}_table_edit.tsv",
                      unbrace(read(COMMON_SMK)))

    def test_resume_reads_the_source_run_not_its_own_output_run(self):
        # The whole point of the split: reading and writing the same run makes
        # Snakemake see the original results as up to date and do nothing.
        code = unbrace(code_only(read(RESUME_SMK)))
        matches = [l for l in code.splitlines()
                   if "4_qiime/{filename}/dna-sequences.fasta" in l]
        self.assertTrue(matches, "no rule declares the rep-seq FASTA")
        for line in matches:
            self.assertIn("{source_dir}", line)
            self.assertNotIn("{run_name}", line)
        self.assertIn('QIIME_DIR = f"{source_dir}/4_qiime"', code)

    def test_resume_rejects_a_source_run_equal_to_the_output_run(self):
        self.assertIn("SOURCE_RUN == run_name", read(RESUME_SMK))

    def test_resume_has_no_delete_inputs_gate(self):
        # Removed with the split: the output run holds only this run's products.
        self.assertNotIn("delete_inputs", code_only(read(RESUME_SMK)))

    def test_resume_and_main_agree_on_the_shared_stage_four_paths(self):
        # The two Snakefiles must name these identically or a resume reads paths
        # the vanilla run never wrote.
        main, resume = unbrace(read(MAIN_SMK)), unbrace(read(RESUME_SMK))
        self.assertIn("4_qiime/{filename}/dna-sequences.fasta", main)
        self.assertIn("4_qiime/{filename}/dna-sequences.fasta", resume)
        # export_all writes the table where common.smk's QIIME_DIR points
        self.assertIn("{run_name}/4_qiime/{filename}/{filename}_table_edit.tsv", main)
        self.assertIn('QIIME_DIR = f"{run_dir}/{run_name}/4_qiime"', code_only(main))

    def test_resume_has_no_qiime_stats_rule(self):
        # Removed: QC/deblur stats no longer come from a QIIME2 step on resume.
        self.assertNotRegex(read(RESUME_SMK),
                            re.compile(r"^rule qiime_stats:", re.MULTILINE))

    def test_resume_declares_no_qiime2_conda_env(self):
        # The whole point of dropping qiime_stats: resume needs no QIIME2 env.
        self.assertNotIn("qiime2.yml", read(RESUME_SMK))


if __name__ == "__main__":
    unittest.main()
