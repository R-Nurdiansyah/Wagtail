# Wagtail — rules and helpers shared by wagtail.smk and wagtail_resume.smk.
# Included by both right after their config block, so a fix here lands in both
# pipelines. The including Snakefile must define:
#   run_dir, run_name, script_dir, db_dir, filenames
#   QIIME_DIR — the 4_qiime/ directory extract_taxonomy reads its table from
#               (the run's own for a normal run, the source run's for a resume)

from pathlib import Path

# ── Archive options (set from wagtail.py --archive-* flags) ───────────────────
def _truthy(v) -> bool:
    return str(v).strip().lower() in {"1", "true", "yes", "on"}

ARCHIVE_RESULT       = _truthy(config.get("archive_result", ""))   # zip 0_/6_/7_
ARCHIVE_ALL          = _truthy(config.get("archive_all", ""))      # zip 0_..7_
ARCHIVE_INTERMEDIATE = str(config.get("archive_intermediate", "")).strip()  # "" | "all" | "1,3,5"

# Stage 4 (4_qiime/) is the --resume bundle, so cleanup KEEPS it by default:
# otherwise re-mapping a finished run against another database would require
# having predicted that need before the first run. --delete-4 opts out for
# leaner runs (the rep-seq FASTAs are the bulk at high sample counts).
# A resume's output run has no 4_qiime/ of its own, so this is a no-op there.
DELETE_4 = _truthy(config.get("delete_4", ""))

def _archive_cli() -> str:
    """Build the wagtail_archive.py flag string for the configured options. Empty = no archiving."""
    parts = []
    if ARCHIVE_ALL:
        parts.append("--archive-all")
    if ARCHIVE_RESULT:
        parts.append("--archive-result")
    if ARCHIVE_INTERMEDIATE:
        parts.append(f"--archive-intermediate {ARCHIVE_INTERMEDIATE}")
    return " ".join(parts)

# ── Timestamp / SQLite ───────────────────────────────────────────────────
# DETERMINISTIC name — must NOT depend on datetime.now(). The cluster-generic
# executor re-parses this .smk inside every remote job, so a now()-based
# timestamp differs between the controller's parse and a job that runs on a
# later day. On a multi-day run the cleanup job would write
# {run_name}_<jobdate>_log.sql while the controller expects
# {run_name}_<controllerdate>_log.sql → MissingOutputException (and cleanup,
# having already deleted intermediates / archived, is falsely marked failed).
# {run_name} is unique per batch; the file's own mtime carries the date.
sql_log = f"{run_dir}/{run_name}/0_logs_wagtail/{run_name}_log.sql"

def tmp_db(filename):
    return f"{run_dir}/{run_name}/0_tmp/{filename}_log.sql"

# Path to the shared bash helper library
BASH_LIB = os.path.join(workflow.basedir, "wagtail_functions.sh")

# ── Marker / reference helpers ────────────────────────────────────────────────
# Single batch sentinel for the per-sample _marker.json files (avoids huge
# sample lists overflowing ARG_MAX when the job is submitted to the cluster).
marker_done = f"{run_dir}/{run_name}/1_marker_id/marker_id.done"

def marker_json(filename: str) -> str:
    """Path to a sample's _marker.json (read at runtime by resolve_reference.py)."""
    return f"{run_dir}/{run_name}/1_marker_id/{filename}_marker.json"

# Runtime reference resolver — called from deblur / mappy / extract_taxonomy.
RESOLVER = f"{script_dir}/resolve_reference.py"

# ── extract_taxonomy ──────────────────────────────────────────────────────────
rule extract_taxonomy:
    group: "wagtail"
    input:
        align       = f"{run_dir}/{run_name}/5_taxonomy_wagtail/{{filename}}/{{filename}}_alignment.tsv",
        table       = f"{QIIME_DIR}/{{filename}}/{{filename}}_table_edit.tsv",
    output:
        condensed = f"{run_dir}/{run_name}/6_condensed_wagtail/{{filename}}_condensed.tsv"
    wildcard_constraints:
        filename = r"[^\.]+"
    params:
        script      = f"{script_dir}/extract_taxonomy.py",
        resolver    = RESOLVER,
        marker_json = lambda wc: marker_json(wc.filename),
        db_dir      = db_dir,
        sample    = "{filename}",
        sqlite_db = lambda wc: tmp_db(wc.filename),
        rule_name = "extract_taxonomy",
        upstream  = "mappy",
        logger    = f"{script_dir}/wagtail_sqlite_logger.py",
        checker   = f"{script_dir}/check_sqlite_status.py",
        annotation= f"{script_dir}/error_annotation.py",
        bash_lib  = BASH_LIB
    conda:
        "envs/mappy.yaml"
    log:
        f"{run_dir}/{run_name}/0_logs_wagtail/{{filename}}/extract_taxonomy.log"
    benchmark:
        f"{run_dir}/{run_name}/0_logs_wagtail/{{filename}}/extract_taxonomy.benchmark.log"
    threads: 1
    resources:
        mem_mb  = 160,
        runtime = "1h"
    shell:
        r"""
        source {params.bash_lib}
        LOGGER={params.logger}
        CHECKER={params.checker}
        wagtail_check_upstream {params.sqlite_db} {wildcards.filename} {params.upstream} \
            "{output.condensed}" \
            && touch {output.condensed} \
            && wagtail_log_fail {params.sqlite_db} {wildcards.filename} {params.rule_name} {log} {params.annotation} \
            && wagtail_cleanup {log} && exit 0

        # Resolve the taxonomy reference at runtime; resolver messages go to the log.
        REF=$(python {params.resolver} \
            --marker-json {params.marker_json} --db-dir {params.db_dir} \
            --kind taxonomy --what path 2> {log})

        # 0 or >1 <marker>_taxonomy* matches → fail this sample. Running without a
        # reference would write database IDs as if they were taxonomy, logged OK.
        if [[ -z "$REF" ]]; then
            touch {output.condensed}
            echo "ERROR: could not resolve a unique *_taxonomy* for {wildcards.filename} in {params.db_dir} (0 or >1 matches; resolver message above)" >> {log}
            wagtail_log_fail {params.sqlite_db} {wildcards.filename} {params.rule_name} {log} {params.annotation}
            wagtail_cleanup {log}
            exit 0
        fi

        set +e
        python {params.script} \
            -i {input.align} -t {input.table} -r "$REF" \
            -o {output.condensed} -s {params.sample} \
            &> {log}
        status=$?
        set -e

        wagtail_handle_status $status {params.sqlite_db} {wildcards.filename} {params.rule_name} {log} {params.annotation} \
            "{output.condensed}"
        wagtail_cleanup {log}
        exit 0
        """

# ── gather_data ───────────────────────────────────────────────────────────────
# Wide fan-in over every sample's two final per-sample outputs, collapsed into a single `all_samples.done` sentinel.
# `localrule` so it runs inside the Snakemake controller.
rule gather_data:
    localrule: True
    input:
        metadata  = expand(f"{run_dir}/{run_name}/7_metadata/{{filename}}/{{filename}}_metadata.tsv", filename=filenames),
        community = expand(f"{run_dir}/{run_name}/6_condensed_wagtail/{{filename}}_condensed.tsv",    filename=filenames)
    output:
        gathered = f"{run_dir}/{run_name}/0_logs_wagtail/all_samples.done"
    shell:
        "mkdir -p $(dirname {output.gathered}) && touch {output.gathered}"

# ── cleanup ───────────────────────────────────────────────────────────────────
rule cleanup:
    group: "cleanup"
    input:
        # Gate on gather_data's single sentinel — NOT the per-sample file lists
        gathered = f"{run_dir}/{run_name}/0_logs_wagtail/all_samples.done"
    output:
        merged        = sql_log,
        cleanup_done  = f"{run_dir}/{run_name}/0_logs_wagtail/cleanup_done.txt",
        full_metadata = f"{run_dir}/{run_name}/7_metadata/{run_name}_full_metadata.tsv"
    params:
        merge_script   = f"{script_dir}/sql_merge.py",
        target         = lambda w, output: str(Path(output.merged).parent.parent),
        tmpdir         = lambda w, output: str(Path(output.merged).parent.parent / "0_tmp"),
        metadata_dir   = f"{run_dir}/{run_name}/7_metadata",
        archive_script = f"{script_dir}/wagtail_archive.py",
        archive_cli    = _archive_cli(),     # "" → no archiving requested
        run_name       = run_name,
        delete_4       = "1" if DELETE_4 else "0"
    conda:
        "envs/mappy.yaml"
    log:
        merger       = f"{run_dir}/{run_name}/0_logs_wagtail/merger.log",
        cleaning     = f"{run_dir}/{run_name}/0_logs_wagtail/cleaning.log",
        archive      = f"{run_dir}/{run_name}/0_logs_wagtail/archive.log",
        full_metadata= f"{run_dir}/{run_name}/0_logs_wagtail/full_metadata.log"
    threads: 1
    resources:
        mem_mb  = 2000,
        runtime = "2h"
    shell:
        r"""

        # Step 1: Merge per-sample SQLite logs (script globs 0_tmp/*_log.sql)
        python {params.merge_script} {output.merged} {params.tmpdir} &> {log.merger}
        sleep 2

        # Step 2: Merge per-sample metadata into one file.
        #   The sorted file list is materialised ONCE into a temp file, then read
        #   from disk for both the header and the bodies. Reading from a file, not
        #   a pipe, cannot SIGPIPE `sort` under `set -o pipefail` at large sample
        #   counts (the old failure mode that made cleanup fail silently).
        #   Still ARG_MAX-safe: no path list ever reaches a command line.
        (
            meta_list=$(mktemp)
            find {params.metadata_dir} -mindepth 2 -name '*_metadata.tsv' -type f \
                | sort > "$meta_list"
            if [[ -s "$meta_list" ]]; then
                # Failed samples leave an empty or one-line ERROR file, so take the
                # header from the first file that really has one.
                hdr=""
                while IFS= read -r f; do
                    IFS= read -r hdr < "$f" && [[ "$hdr" == sample-id* ]] && break
                    hdr=""
                done < "$meta_list"
                if [[ -n "$hdr" ]]; then printf '%s\n' "$hdr"; fi > {output.full_metadata}
                while IFS= read -r f; do tail -n +2 -q "$f"; done < "$meta_list" \
                    >> {output.full_metadata}
            else
                : > {output.full_metadata}
            fi
            rm -f "$meta_list"
        ) &> {log.full_metadata}

        # Step 3: Drop the scratch dir, then (optionally) archive. 0_tmp is
        #         removed first so it never lands in a 0_ archive; the 1-5
        #         intermediates are still present here for --archive-intermediate
        #         / --archive-all.
        rm -rf {params.tmpdir}
        if [[ -n "{params.archive_cli}" ]]; then
            python {params.archive_script} \
                --run-dir  {params.target} \
                --run-name {params.run_name} \
                {params.archive_cli} \
                &> {log.archive}
        else
            echo "No archiving requested" &> {log.archive}
        fi

        # Step 4: Delete the intermediate stage directories. 4_qiime/ is spared —
        # it is the --resume bundle, and keeping it means any finished run can be
        # re-mapped against a different database later without re-running Deblur.
        # On a resume this is the OUTPUT run; the source run is never touched.
        rm -rf {params.target}/1_* {params.target}/2_* {params.target}/3_* {params.target}/5_*
        if [[ "{params.delete_4}" == "1" ]]; then
            rm -rf {params.target}/4_*
            echo "Cleanup completed (4_qiime deleted: --delete-4; this run can no longer be resumed)" &> {log.cleaning}
        else
            echo "Cleanup completed (4_qiime kept for --resume; pass --delete-4 to remove)" &> {log.cleaning}
        fi
        touch {output.cleanup_done}
        """
