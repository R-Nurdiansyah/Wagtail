# Wagtail RESUME pipeline (v1.2) — DRAFT
# ──────────────────────────────────────────────────────────────────────────────
# Runs the SECOND HALF of Wagtail on already-produced intermediate results,
# typically to re-map an already-denoised run against a DIFFERENT database:
#   prepare_markers → mappy → extract_taxonomy ──┐
#                       └──→ metadata_creation ──┴→ gather_data → cleanup
#
# Triggered by:  wagtail.py --resume --amplicon 16S|18S|ITS|CO1 [--previous-metadata F] ...
#
# A resume READS one run and WRITES another:
#     reads   run/<source_run>/4_qiime/     (the finished run; never modified)
#     writes  run/<run_name>/               (a NEW run directory)
# They must differ. With a single directory Snakemake finds the original run's
# 6_/7_/0_ outputs already present, reports "nothing to be done", and never
# mentions the inputs — an up-to-date branch is pruned before input existence is
# checked, so a missing 4_qiime/ is silently masked.
#
# REQUIRED INPUTS — under run/<source_run>/ for EVERY sample in sample_list.
# Nothing here produces them; they are the finished run's stage 4, which as of
# v1.2.2 is a single directory holding exactly the resume bundle and is KEPT by
# that run's cleanup unless it was given --delete-4:
#     4_qiime/<s>/dna-sequences.fasta        → mappy
#     4_qiime/<s>/<s>_table_edit.tsv         → extract_taxonomy
#
# 4_qiime also carries qc_stat/<s>/stats.csv and deblur_stat/<s>/stats.csv. This
# pipeline does not read them yet — QC/deblur columns come from previous_metadata,
# which now defaults to the source run's own full metadata. Wiring
# metadata_creation to read the stats directly is the next step.
#
# OPTIONAL INPUT — the vanilla run's combined metadata, any path:
#     <old_run>_full_metadata.tsv                       → metadata_creation
#   Its QC + deblur columns are recovered per sample and joined to the NEW mappy
#   metadata; the old mappy columns are replaced. Without it, 7_metadata/ holds
#   mappy-only metadata — the taxonomy profiles (6_condensed_wagtail/) are the
#   same either way. No QIIME2 environment is needed on resume.
#   Do NOT place it at run/<run_name>/7_metadata/<run_name>_full_metadata.tsv:
#   that is cleanup's OUTPUT path and would be overwritten / short-circuit the DAG.
#
# REQUIRED CONFIG:
#     sample_list        — one sample per line (same list used by the vanilla run)
#     source_run         — the finished run to read 4_qiime/ from (--from-run)
#     run_name           — the NEW run/<run_name>/ to write results into
#                          (--run-name, or run_name: in config.yaml)
#     amplicon           — 16S | 18S | ITS | CO1. MANDATORY: a resume always runs
#                          after a vanilla run, so the amplicon is already known.
#                          No auto-detect; prepare_markers writes a forced marker
#                          JSON per sample so resolve_reference.py can pick the
#                          <amplicon>_database* / <amplicon>_taxonomy* in database/.
# OPTIONAL CONFIG:
#     previous_metadata  — path to the vanilla run's <run>_full_metadata.tsv.
#
# DATABASE: database/ must contain EXACTLY ONE <amplicon>_database* and exactly
# one <amplicon>_taxonomy* file. resolve_reference.py returns "" on 0 or >1
# matches, so a stale copy of the old database sitting next to the new one makes
# every sample soft-fail. Run `wagtail.py --check-db --amplicon X` first.
#
# Differences from the main pipeline (intentional):
#   - No marker_id / manifest / import_and_qc / deblur / export_all.
#   - No qiime_stats: QC/deblur stats come from previous_metadata (or are omitted).
#   - mappy is the single ENTRY rule: it does NOT seed or check an upstream SQLite
#     status — there is no in-run upstream. Logging simply STARTS there; it guards
#     its PROVIDED input instead (missing/empty FASTA → soft-fail). Downstream
#     rules (extract_taxonomy, metadata_creation) keep their normal upstream
#     check against "mappy", which passes because mappy logged this run.
#   - cleanup behaves exactly as in main and needs no special-casing: the output
#     run holds only this run's own products (1_marker_id/, 5_taxonomy_wagtail/,
#     6_, 7_, 0_), so deleting 1_-5_ there cannot touch the source run's
#     4_qiime/. Resume the same source again as often as you like.
#
# TODO (generalisation): make the entry stage configurable (config["from_stage"])
# and auto-wire each rule's provided inputs from the stage number. For now the
# entry point is hard-set to `mappy` (stage 5).

import os

# ── Directories ──────────────────────────────────────────────────────────────
parent_dir = os.path.dirname(workflow.basedir)
db_dir     = os.path.join(parent_dir, "database")
script_dir = os.path.join(parent_dir, "bin")
run_dir    = os.path.join(parent_dir, "run")

# ── Config ───────────────────────────────────────────────────────────────────
configfile: "config.yaml"

filename_list = config["sample_list"]
filenames     = [line.strip() for line in open(filename_list) if line.strip()]
run_name      = config["run_name"]          # OUTPUT run (written)

# SOURCE run (read-only): the finished run whose 4_qiime/ supplies the inputs.
SOURCE_RUN = str(config.get("source_run", "")).strip()
if not SOURCE_RUN:
    raise WorkflowError(
        "wagtail_resume requires source_run — the finished run to read 4_qiime/ "
        "from. Pass `wagtail.py --resume --from-run <run>` (or set `source_run:` "
        "in config.yaml).")
if SOURCE_RUN == run_name:
    raise WorkflowError(
        f"source_run and run_name are both {run_name!r}. A resume must write to a "
        "different run directory than it reads, or Snakemake sees the original "
        "run's results as up to date and does nothing. Pass "
        f"`--run-name {run_name}_<database>`.")

source_dir = f"{run_dir}/{SOURCE_RUN}"
if not os.path.isdir(f"{source_dir}/4_qiime"):
    raise WorkflowError(
        f"{source_dir}/4_qiime not found — nothing to resume from. That run's "
        "cleanup may have been given --delete-4, or the run predates v1.2.2. "
        "Unpack it from <run>_intermediate.zip, or re-run the first half.")

# Amplicon is MANDATORY for a resume: the vanilla run already established it,
# so there is no auto-detect path. Fail at parse time, before any job is
# submitted, if it is missing or not one of the four supported markers.
_VALID        = {"16S", "18S", "ITS", "CO1"}
_AMPLICON_RAW = str(config.get("amplicon", "")).strip()
AMPLICON      = _AMPLICON_RAW.upper()
if AMPLICON in {"", "ALL"}:
    raise WorkflowError(
        "wagtail_resume requires an explicit amplicon. Pass "
        "`wagtail.py --resume --amplicon 16S|18S|ITS|CO1` (or set "
        "`amplicon:` in config.yaml). Auto-detect is not supported on resume.")
if AMPLICON not in _VALID:
    raise WorkflowError(f"config amplicon={_AMPLICON_RAW!r} invalid. "
                        f"Choose one of {', '.join(sorted(_VALID))}.")

# Previous full metadata — the source of the QC/deblur columns. An explicit
# previous_metadata wins and must exist (a typo fails before any job is
# submitted). Otherwise the source run's own combined metadata is used when it
# is there, so the common case needs no flag; when it is absent the per-sample
# metadata is simply mappy-only.
PREVIOUS_METADATA = str(config.get("previous_metadata", "")).strip()
if PREVIOUS_METADATA:
    PREVIOUS_METADATA = os.path.abspath(PREVIOUS_METADATA)
    if not os.path.isfile(PREVIOUS_METADATA):
        raise WorkflowError(f"previous_metadata not found: {PREVIOUS_METADATA}")
else:
    _default_prev = f"{source_dir}/7_metadata/{SOURCE_RUN}_full_metadata.tsv"
    PREVIOUS_METADATA = os.path.abspath(_default_prev) if os.path.isfile(_default_prev) else ""

# Entry stage is hard-set to `mappy` (stage 5) for now; see the header TODO for
# the planned config["from_stage"] generalisation.

full_metadata_out = f"{run_dir}/{run_name}/7_metadata/{run_name}_full_metadata.tsv"
if PREVIOUS_METADATA and os.path.abspath(full_metadata_out) == PREVIOUS_METADATA:
    raise WorkflowError(
        f"previous_metadata must not be this run's own output "
        f"({full_metadata_out}); copy it elsewhere or use a different run_name.")

# ── Shared helpers + extract_taxonomy / gather_data / cleanup ────────────────
QIIME_DIR = f"{source_dir}/4_qiime"   # the SOURCE run's stage 4 (read-only)
include: "common.smk"

# ── rule all ─────────────────────────────────────────────────────────────────
rule all:
    input:
        expand(f"{run_dir}/{run_name}/6_condensed_wagtail/{{filename}}_condensed.tsv", filename=filenames),
        f"{run_dir}/{run_name}/7_metadata/{run_name}_full_metadata.tsv",
        sql_log
    localrule: True
    default_target: True   # common.smk's rules are defined before this one

# ── prepare_markers ──────────────────────────────────────────────────────────
# Write a forced OK marker JSON (reference = DB_<amplicon>) for every sample so
# mappy / extract_taxonomy can resolve their reference at runtime. Always
# regenerated: any marker JSONs left over from the vanilla run are overwritten,
# which is what we want — the user-supplied amplicon is the source of truth.
rule prepare_markers:
    localrule: True
    input:
        sample_list = filename_list
    output:
        sentinel = marker_done
    params:
        forced_script = f"{script_dir}/write_forced_markers.py",
        marker_dir    = f"{run_dir}/{run_name}/1_marker_id",
        amplicon      = AMPLICON,
    shell:
        r"""
        mkdir -p {params.marker_dir}
        python {params.forced_script} \
            --sample-list {input.sample_list} \
            --output-dir  {params.marker_dir} \
            --marker      {params.amplicon}
        touch {output.sentinel}
        """

# ── mappy (ENTRY — no upstream check) ────────────────────────────────────────
rule mappy:
    group: "wagtail"
    input:
        F       = f"{source_dir}/4_qiime/{{filename}}/dna-sequences.fasta",
        markers = marker_done,
    output:
        align = f"{run_dir}/{run_name}/5_taxonomy_wagtail/{{filename}}/{{filename}}_alignment.tsv",
        meta  = f"{run_dir}/{run_name}/5_taxonomy_wagtail/{{filename}}/{{filename}}_metadata.tsv"
    wildcard_constraints:
        filename = r"[^\.]+"
    params:
        script      = f"{script_dir}/mappy_script.py",
        resolver    = RESOLVER,
        marker_json = lambda wc: marker_json(wc.filename),
        db_dir      = db_dir,
        sample      = "{filename}",
        sqlite_db   = lambda wc: tmp_db(wc.filename),
        rule_name   = "mappy",
        logger      = f"{script_dir}/wagtail_sqlite_logger.py",
        annotation  = f"{script_dir}/error_annotation.py",
        bash_lib    = BASH_LIB
    conda:
        "envs/mappy.yaml"
    log:
        f"{run_dir}/{run_name}/0_logs_wagtail/{{filename}}/mappy.log"
    threads: 1
    resources:
        mem_mb  = 4000,
        runtime = "12h"
    shell:
        r"""
        source {params.bash_lib}
        LOGGER={params.logger}
        mkdir -p $(dirname {output.align}) $(dirname {log}) $(dirname {params.sqlite_db})

        # Resume entry point: logging STARTS here — no upstream to seed or check.
        # Instead, guard the PROVIDED input: a sample that failed deblur in the
        # vanilla run has an empty (touched) FASTA → soft-fail, same as the
        # vanilla upstream check would have.
        if [[ ! -s {input.F} ]]; then
            touch {output.align} {output.meta}
            echo "Provided rep-seqs FASTA missing or empty for {wildcards.filename}" > {log}
            wagtail_log_fail {params.sqlite_db} {wildcards.filename} {params.rule_name} {log} {params.annotation}
            wagtail_cleanup {log}
            exit 0
        fi

        # Resolver diagnostics go to stderr; capture them into the log so an
        # empty REF is explained in the sample log, not just the job stderr.
        REF=$(python {params.resolver} \
            --marker-json {params.marker_json} --db-dir {params.db_dir} \
            --kind database --what path 2> {log})

        # resolve_reference prints "" on 0 or >1 <amplicon>_database* matches
        # (e.g. old + new database both present). Soft-fail loudly rather than
        # hand mappy_script.py an empty reference.
        if [[ -z "$REF" ]]; then
            touch {output.align} {output.meta}
            echo "ERROR: could not resolve a unique *_database* for {wildcards.filename} in {params.db_dir} (0 or >1 matches; resolver message above)" >> {log}
            wagtail_log_fail {params.sqlite_db} {wildcards.filename} {params.rule_name} {log} {params.annotation}
            wagtail_cleanup {log}
            exit 0
        fi

        set +e
        python {params.script} \
            -i {input.F} -r "$REF" \
            -a {output.align} -m {output.meta} -s {params.sample} \
            &> {log}
        status=$?
        set -e

        wagtail_handle_status $status {params.sqlite_db} {wildcards.filename} {params.rule_name} {log} {params.annotation} \
            "{output.align} {output.meta}"
        wagtail_cleanup {log}
        exit 0
        """

# ── metadata_creation (resume variant) ───────────────────────────────────────
# Upstream is mappy (not qiime_stats). QC/deblur columns are recovered from the
# optional previous full metadata by wagtail_metadata_resume.py; without it the
# per-sample metadata is mappy-only. The previous file is declared as an input
# only when given, so a change to it re-triggers this rule.
rule metadata_creation:
    group: "wagtail"
    input:
        final_mappy = f"{run_dir}/{run_name}/5_taxonomy_wagtail/{{filename}}/{{filename}}_metadata.tsv",
        previous    = [PREVIOUS_METADATA] if PREVIOUS_METADATA else []
    output:
        directory = directory(f"{run_dir}/{run_name}/7_metadata/{{filename}}"),
        final     = f"{run_dir}/{run_name}/7_metadata/{{filename}}/{{filename}}_metadata.tsv"
    wildcard_constraints:
        filename = r"[^\.]+"
    params:
        script     = f"{script_dir}/wagtail_metadata_resume.py",
        prev_flag  = f"--previous-metadata {PREVIOUS_METADATA}" if PREVIOUS_METADATA else "",
        sqlite_db  = lambda wc: tmp_db(wc.filename),
        sample     = "{filename}",
        rule_name  = "metadata_creation",
        upstream   = "mappy",
        logger     = f"{script_dir}/wagtail_sqlite_logger.py",
        checker    = f"{script_dir}/check_sqlite_status.py",
        annotation = f"{script_dir}/error_annotation.py",
        bash_lib   = BASH_LIB
    conda:
        "envs/mappy.yaml"
    log:
        f"{run_dir}/{run_name}/0_logs_wagtail/{{filename}}/metadata.log"
    threads: 1
    resources:
        mem_mb  = 320,
        runtime = "1h"
    shell:
        r"""
        source {params.bash_lib}
        LOGGER={params.logger}
        CHECKER={params.checker}
        wagtail_check_upstream {params.sqlite_db} {wildcards.filename} {params.upstream} \
            "{output.final}" \
            && mkdir -p {output.directory} && touch {output.final} \
            && wagtail_log_fail {params.sqlite_db} {wildcards.filename} {params.rule_name} {log} {params.annotation} \
            && wagtail_cleanup {log} && exit 0

        set +e
        python {params.script} \
            --mappy-file  {input.final_mappy} \
            --sample      {params.sample} \
            --output-path {output.directory} \
            {params.prev_flag} \
            &> {log}
        status=$?
        set -e

        if [[ $status -ne 0 ]]; then
            mkdir -p {output.directory}
            echo "ERROR: metadata_creation failed for {wildcards.filename}" > {output.final}
            wagtail_log_fail {params.sqlite_db} {wildcards.filename} {params.rule_name} {log} {params.annotation}
        else
            wagtail_log_ok {params.sqlite_db} {wildcards.filename} {params.rule_name} {log}
        fi
        wagtail_cleanup {log}
        exit 0
        """
