#!/usr/bin/env python3
"""
wagtail.py  –  Wagtail pipeline v1.2 wrapper

A thin launcher around the Snakemake workflow. It consumes a small set of
Wagtail-specific flags and forwards everything else, unchanged, to Snakemake.

Usage
-----
Run the pipeline (all unrecognised flags are forwarded to Snakemake):
    python wagtail.py --use-conda -c 8 --configfile pipeline/config.yaml

Run for a single amplicon only (16S, 18S, ITS, or CO1):
    python wagtail.py --amplicon 16S --use-conda -c 8 --configfile pipeline/config.yaml
    python wagtail.py --amplicon ITS --use-conda -c 8 --configfile pipeline/config.yaml

Re-map a finished run against a different database (runs the second half:
mappy → end) using pipeline/wagtail_resume.smk. A resume READS the finished
run's 4_qiime/ and WRITES to a NEW run directory, so the original results stay
intact and Snakemake does not just report "nothing to be done":
    # reads run/zymo/4_qiime/, writes run/zymo_gg2/
    python wagtail.py --resume --from-run zymo --run-name zymo_gg2 \
        --amplicon 16S --use-conda -c 8 --configfile pipeline/config.yaml
  --from-run   MANDATORY on resume: the finished run to read 4_qiime/ from.
  --run-name   overrides config.yaml's run_name (where results are written).
               Must differ from --from-run.
  --amplicon   MANDATORY on resume (the original run already established it).
  --previous-metadata  OPTIONAL override; by default the source run's
               7_metadata/<from-run>_full_metadata.tsv is used when present,
               so QC/deblur columns carry over with no flag at all.

Archive run outputs during cleanup (any combination):
    # final results only (0_/6_/7_) → <run>_final_results.zip
    python wagtail.py --archive-result --use-conda -c 8 --configfile pipeline/config.yaml
    # selected intermediates (1-5) → <run>_intermediate.zip
    python wagtail.py --archive-intermediate all --use-conda -c 8 ...
    python wagtail.py --archive-intermediate 1,3,5 --use-conda -c 8 ...
    python wagtail.py --archive-intermediate 2 4   --use-conda -c 8 ...
    # everything (0_..7_) → <run>_all_results.zip
    python wagtail.py --archive-all --use-conda -c 8 --configfile pipeline/config.yaml

Stage 4 (4_qiime/) is KEPT by cleanup so any finished run can be resumed later.
Pass --delete-4 to remove it too (leaner runs, but no resume without re-running
Deblur):
    python wagtail.py --delete-4 --use-conda -c 8 --configfile pipeline/config.yaml

Scan database directory for required files and validate taxonomy TSVs:
    python wagtail.py --check-db
    python wagtail.py --check-db --amplicon ITS
    python wagtail.py --check-db --db-dir /custom/path/to/database

List all database files detected in the database directory:
    python wagtail.py --list-db
    python wagtail.py --list-db --amplicon CO1
    python wagtail.py --list-db --db-dir /custom/path/to/database

Print Wagtail version:
    python wagtail.py --version
"""

from __future__ import annotations

import glob
import os
import sys
from dataclasses import dataclass
from typing import NoReturn

# ── paths ─────────────────────────────────────────────────────────────────────
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DB_DIR   = os.path.join(BASE_DIR, "database")
SMK_DIR  = os.path.join(BASE_DIR, "pipeline")
SMK_FILE   = os.path.join(SMK_DIR, "wagtail.smk")
SMK_RESUME = os.path.join(SMK_DIR, "wagtail_resume.smk")
BIN_DIR    = os.path.join(BASE_DIR, "bin")

VERSION = "1.2.2"

# ── database specification ────────────────────────────────────────────────────
MARKERS = ["16S", "18S", "ITS", "CO1"]

# (db_type, glob_suffix, skip_for_16S, description)
DB_SPECS = [
    ("identification", "_database*", False, "Marker identification (identify_amplicon.py)"),
    ("deblur_ref",     "_deblur*",   True,  "Deblur reference (denoise-other; built-in for 16S)"),
    ("taxonomy",       "_taxonomy*",  False, "Taxonomy reference (mappy + extract_taxonomy)"),
]

# Removed in v1.2.2 — kept only so these exit with a migration message instead of
# being forwarded to Snakemake as an unrecognised argument.
_GG2_ALIASES = ("--gg2", "--greengenes", "--greengenes2", "--green_genes")


def _die(msg: str) -> NoReturn:
    """Print a usage error to stderr and exit 1 (argparse-style)."""
    print(msg, file=sys.stderr)
    sys.exit(1)


# ── low-level flag consumption ────────────────────────────────────────────────
# These mutate the args list in place, popping Wagtail-specific flags so that
# whatever remains can be forwarded verbatim to Snakemake.

def _pop_flag(args: list[str], flag: str, has_value: bool = False):
    """Remove *flag* (and optionally its following value) from args in-place.
    Returns the value if has_value=True, else True if the flag was present.
    """
    if flag not in args:
        return None
    idx = args.index(flag)
    args.pop(idx)
    if has_value:
        if idx >= len(args):
            _die(f"{flag} requires an argument")
        return args.pop(idx)
    return True


def _pop_any_flag(args: list[str], flags) -> bool:
    """Pop every occurrence of any flag in *flags*; return True if any matched."""
    found = False
    for flag in flags:
        if _pop_flag(args, flag):
            found = True
    return found


def _is_archive_token(tok: str) -> bool:
    """True if *tok* is a valid --archive-intermediate value token:
    'all', or a (comma-separated) group of digits."""
    if tok == "all":
        return True
    parts = [p for p in tok.split(",") if p]
    return bool(parts) and all(p.isdigit() for p in parts)


def _pop_archive_intermediate(args: list[str]) -> str | None:
    """Remove --archive-intermediate and its following value token(s) in-place.

    Accepts 'all' or integers 1-5, given space- and/or comma-separated, e.g.
        --archive-intermediate all
        --archive-intermediate 1,3,5
        --archive-intermediate 1 3 5
    Returns None if absent, 'all', or a comma-joined sorted-unique digit string.
    """
    flag = "--archive-intermediate"
    if flag not in args:
        return None
    idx = args.index(flag)
    args.pop(idx)

    raw = []
    while idx < len(args) and _is_archive_token(args[idx]):
        raw.append(args.pop(idx))
    if not raw:
        _die(f"{flag} requires 'all' or integers 1-5")

    parts = [p for tok in raw for p in tok.split(",") if p]
    if "all" in parts:
        return "all"

    nums = sorted({int(p) for p in parts})
    for n in nums:
        if not 1 <= n <= 5:
            _die(f"{flag}: {n} out of range (choose 1-5 or 'all')")
    return ",".join(str(n) for n in nums)


# ── parsed options ────────────────────────────────────────────────────────────

@dataclass
class Options:
    """Wagtail-specific options parsed from the command line, plus the
    leftover arguments to forward to Snakemake."""
    db_dir: str
    amplicon: str | None              # canonical marker, or None for auto-detect
    active_markers: list[str]         # markers the db commands operate on
    check_db: bool
    list_db: bool
    use_resume: bool                  # run the resume pipeline (second half)
    from_run: str | None              # --resume only: run to read 4_qiime/ from
    run_name: str | None              # override config.yaml's run_name (output run)
    previous_metadata: str | None     # --resume only: overrides the source run's default
    delete_4: bool                    # let cleanup delete 4_qiime/ too (default: keep)
    archive_result: bool
    archive_all: bool
    archive_intermediate: str | None  # None | 'all' | '1,3,5'
    snakemake_args: list[str]

    def config_overrides(self) -> list[str]:
        """`--config KEY=VALUE ...` entries to inject for the Snakemake run.

        Emitted as a single --config block so later entries can't clobber
        earlier ones. The .smk reads these via config.get(...).
        """
        overrides = []
        if self.amplicon:
            overrides.append(f"amplicon={self.amplicon}")
        if self.from_run:
            overrides.append(f"source_run={self.from_run}")
        if self.run_name:
            overrides.append(f"run_name={self.run_name}")
        if self.previous_metadata:
            overrides.append(f"previous_metadata={self.previous_metadata}")
        if self.delete_4:
            overrides.append("delete_4=true")
        if self.archive_result:
            overrides.append("archive_result=true")
        if self.archive_all:
            overrides.append("archive_all=true")
        if self.archive_intermediate:
            overrides.append(f"archive_intermediate={self.archive_intermediate}")
        return ["--config", *overrides] if overrides else []


def parse_options(argv: list[str]) -> Options:
    """Consume every Wagtail-specific flag from *argv* and return an Options.
    Whatever is left in the working list becomes Options.snakemake_args."""
    args = list(argv)

    db_dir = _pop_flag(args, "--db-dir", has_value=True) or DB_DIR

    amplicon = _parse_amplicon(args)
    active_markers = [amplicon] if amplicon else MARKERS

    return Options(
        db_dir               = db_dir,
        amplicon             = amplicon,
        active_markers       = active_markers,
        check_db             = bool(_pop_flag(args, "--check-db")),
        list_db              = bool(_pop_flag(args, "--list-db")),
        use_resume           = bool(_pop_flag(args, "--resume")),
        from_run             = _pop_flag(args, "--from-run", has_value=True),
        run_name             = _pop_flag(args, "--run-name", has_value=True),
        previous_metadata    = _pop_flag(args, "--previous-metadata", has_value=True),
        delete_4             = bool(_pop_flag(args, "--delete-4")),
        archive_result       = bool(_pop_flag(args, "--archive-result")),
        archive_all          = bool(_pop_flag(args, "--archive-all")),
        archive_intermediate = _pop_archive_intermediate(args),
        snakemake_args       = args,
    )


def _parse_amplicon(args: list[str]) -> str | None:
    """Pop --amplicon and return its canonical (upper-case) marker, or None."""
    raw = _pop_flag(args, "--amplicon", has_value=True)
    if raw is None:
        return None
    amplicon = raw.upper()
    if amplicon not in MARKERS:
        _die(f"Unknown amplicon {raw!r}. Choose from: {', '.join(MARKERS)}")
    return amplicon


# ── database commands ─────────────────────────────────────────────────────────

def _find(db_dir: str, marker: str, suffix: str) -> list[str]:
    return sorted(glob.glob(os.path.join(db_dir, f"{marker}{suffix}")))


def _amplicon_filter_note(markers: list[str]) -> None:
    if markers != MARKERS:
        print(f"  Amplicon filter: {', '.join(markers)}\n")


def list_databases(db_dir: str, markers: list[str]) -> int:
    """Print a formatted table of all detected database files. Returns 0."""
    col = 16
    print(f"\nDatabase directory: {db_dir}\n")
    _amplicon_filter_note(markers)
    print(f"  {'Marker':<8} {'Type':<{col}} {'File'}")
    print(f"  {'-'*6}   {'-'*col}   {'-'*50}")

    for marker in markers:
        for db_type, suffix, skip_16s, _ in DB_SPECS:
            if marker == "16S" and skip_16s:
                print(f"  {marker:<8} {db_type:<{col}} (built-in QIIME2 reference)")
                continue
            matches = _find(db_dir, marker, suffix)
            if matches:
                for m in matches:
                    print(f"  {marker:<8} {db_type:<{col}} {os.path.basename(m)}")
            else:
                print(f"  {marker:<8} {db_type:<{col}} [NOT FOUND]")

    print()
    return 0


def _check_db_file(db_dir: str, marker: str, db_type: str, suffix: str):
    """Presence/uniqueness/size check for one (marker, db_type).
    Returns (ok, message, taxonomy_path_or_None)."""
    matches = _find(db_dir, marker, suffix)
    if not matches:
        return False, f"[{marker}] {db_type}: no file matching '{marker}{suffix}'", None
    if len(matches) > 1:
        names = [os.path.basename(m) for m in matches]
        return False, f"[{marker}] {db_type}: multiple matches (expected 1): {names}", None
    path = matches[0]
    if os.path.getsize(path) == 0:
        return False, f"[{marker}] {db_type}: file is empty: {os.path.basename(path)}", None
    tax = path if db_type == "taxonomy" else None
    return True, f"[{marker}] {db_type:<16} OK  {os.path.basename(path)}", tax


def check_databases(db_dir: str, markers: list[str]) -> int:
    """
    1. Verify that every required database file is present (exactly one match
       per pattern) and non-empty.
    2. Validate the taxonomy TSV files using check_db_taxonomy.py.
    Returns 0 on pass, 1 on any issue.
    """
    print(f"\nChecking databases in: {db_dir}\n")
    _amplicon_filter_note(markers)

    problems: list[str] = []
    taxonomy_ok: list[str] = []   # taxonomy TSVs that passed the presence check

    # ── presence / uniqueness check ───────────────────────────────────────────
    for marker in markers:
        for db_type, suffix, skip_16s, _ in DB_SPECS:
            if marker == "16S" and skip_16s:
                print(f"  [{marker}] {db_type:<16} OK  (built-in QIIME2 reference)")
                continue
            ok, message, tax = _check_db_file(db_dir, marker, db_type, suffix)
            print(f"  {message}" if ok else f"  ✗ {message}")
            if not ok:
                problems.append(message)
            elif tax:
                taxonomy_ok.append(tax)

    # ── taxonomy format check ─────────────────────────────────────────────────
    problems.extend(_check_taxonomy_formats(taxonomy_ok))

    # ── summary ───────────────────────────────────────────────────────────────
    print(f"\n{'='*70}")
    if problems:
        print(f"  ISSUES FOUND — {len(problems)} problem(s):")
        for p in problems:
            print(f"    • {p}")
    else:
        print("  PASS — all databases present and taxonomy formats valid")
    print(f"{'='*70}\n")

    return 1 if problems else 0


def _check_taxonomy_formats(taxonomy_ok: list[str]) -> list[str]:
    """Validate the plain-TSV taxonomy files; return a list of problem strings."""
    # Import here (but unconditionally) so a problem with check_db_taxonomy.py is
    # caught even when no TSV files happen to be present.
    sys.path.insert(0, BIN_DIR)
    from check_db_taxonomy import check_file, summarise   # noqa: E402

    # check_db_taxonomy.py uses plain open(), so only validate uncompressed TSVs.
    tsv_files = [p for p in taxonomy_ok
                 if not any(p.endswith(ext) for ext in (".gz", ".fasta", ".fa", ".qza"))]

    if not tsv_files:
        if taxonomy_ok:
            skipped = ", ".join(os.path.basename(p) for p in taxonomy_ok)
            print(f"\n  (Taxonomy format check skipped for compressed/non-TSV files: {skipped})")
            print("   Run bin/check_db_taxonomy.py directly to check these files.")
        return []

    print(f"\nValidating taxonomy format ({len(tsv_files)} file(s))...")
    problems = []
    for path in tsv_files:
        results = check_file(path)
        summarise(results, os.path.basename(path))
        bad = [r for r in results if not r.ok]
        if bad:
            problems.append(
                f"Taxonomy format errors in {os.path.basename(path)} "
                f"({len(bad)} row(s) with issues)"
            )
    return problems


# ── pipeline runner ───────────────────────────────────────────────────────────

def _select_snakefile(use_resume: bool) -> str:
    """Pick the Snakefile for this run."""
    return SMK_RESUME if use_resume else SMK_FILE


def run_pipeline(snakemake_args: list[str], use_resume: bool = False) -> None:
    """Invoke the Snakemake CLI in-process with the chosen Snakefile."""
    args = list(snakemake_args)
    if not any(a in ("-s", "--snakefile") for a in args):
        smk = _select_snakefile(use_resume)
        if not os.path.isfile(smk):
            _die(f"Snakefile not found: {smk}")
        args = ["-s", smk] + args

    sys.argv = ["snakemake"] + args
    import runpy
    try:
        runpy.run_module("snakemake", run_name="__main__")
    except Exception as e:
        print("Could not run Snakemake CLI. Check your Snakemake installation.",
              file=sys.stderr)
        print(str(e), file=sys.stderr)
        sys.exit(1)


# ── entry point ───────────────────────────────────────────────────────────────

def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)

    if "--version" in argv:
        print(f"Wagtail {VERSION}")
        return 0

    if _pop_any_flag(argv, _GG2_ALIASES):
        _die("--gg2 was removed in v1.2.2: reference databases are resolved at "
             "runtime, so there is no separate GreenGenes2 pipeline. Put the GG2 "
             "files in database/ under the normal 16S_database* / 16S_taxonomy* "
             "names and run without the flag.")

    opts = parse_options(argv)

    # A resume always follows a vanilla run, so the amplicon is already known;
    # wagtail_resume.smk has no auto-detect path and will refuse to parse
    # without it. Fail here with a clearer message than the WorkflowError.
    if opts.use_resume and not opts.amplicon:
        _die("--resume requires --amplicon 16S|18S|ITS|CO1 "
             "(the amplicon of the vanilla run you are resuming).")
    # A resume READS one run and WRITES another. Without that split, Snakemake
    # finds the original run's 6_/7_/0_ outputs already present and reports
    # "nothing to be done" — and never even mentions the inputs, because an
    # up-to-date branch is pruned before input existence is checked.
    if opts.use_resume and not opts.from_run:
        _die("--resume requires --from-run NAME — the finished run whose "
             "4_qiime/ is read. Results go to a DIFFERENT run: set --run-name, "
             "or run_name in the config file.")
    if opts.from_run and not opts.use_resume:
        _die("--from-run only applies with --resume.")
    if opts.from_run and opts.run_name and opts.from_run == opts.run_name:
        _die(f"--from-run and --run-name are both {opts.from_run!r}. A resume must "
             "write to a different run directory than it reads, or Snakemake "
             "treats the original run's results as up to date and does nothing. "
             f"Try --run-name {opts.from_run}_<database>.")
    # When --run-name is omitted the output name comes from the config file,
    # which is not parsed here; wagtail_resume.smk makes the authoritative check.
    if opts.delete_4 and opts.use_resume:
        _die("--delete-4 applies to a normal run, not --resume (a resume never "
             "writes 4_qiime/ into its own run directory).")
    if opts.previous_metadata:
        if not opts.use_resume:
            _die("--previous-metadata only applies with --resume.")
        if not os.path.isfile(opts.previous_metadata):
            _die(f"--previous-metadata file not found: {opts.previous_metadata}")
        # Make it absolute now: the .smk resolves relative paths against its own
        # cwd, which need not be where the user invoked wagtail.py.
        opts.previous_metadata = os.path.abspath(opts.previous_metadata)

    # Database-inspection commands short-circuit the pipeline.
    if opts.check_db:
        return check_databases(opts.db_dir, opts.active_markers)
    if opts.list_db:
        return list_databases(opts.db_dir, opts.active_markers)

    # Forward to Snakemake, injecting the config overrides built from our flags.
    run_pipeline(opts.snakemake_args + opts.config_overrides(),
                 use_resume=opts.use_resume)
    return 0


if __name__ == "__main__":
    sys.exit(main())
