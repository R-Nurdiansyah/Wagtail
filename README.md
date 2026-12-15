![Wagtail Logo](https://github.com/R-Nurdiansyah/Wagtail/blob/development/wagtail_logo_(29-7-2024).png?raw=true)

# Wagtail
_Version 1.2.3_
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19547170.svg)](https://doi.org/10.5281/zenodo.19547170)
[![Databases](https://img.shields.io/badge/databases-10.5281%2Fzenodo.21817761-blue)](https://doi.org/10.5281/zenodo.21817761)

Wagtail is an accurate and scalable tool to analyze amplicon sequencing datasets with easy-to-swap reference databases. As of version 1.2, Wagtail supports **16S, 18S, ITS, and CO1** amplicon sequences sequenced from the Illumina platform.\
The tool is a combination of Qiime 2 [Deblur](https://library.qiime2.org/plugins/qiime2/q2-deblur/overview) plugin for quality control and [Minimap2](https://github.com/lh3/minimap2) aligner to align representative sequences from Deblur. The result is a taxonomy profile in the format of condensed and running metadata. The combination is weaved using [Snakemake](https://snakemake.github.io/) to allow easy reproducibility, benchmarking, and packaging.\
[Minimap2](https://github.com/lh3/minimap2), in the form of its Python interface (Mappy), is chosen for its versatility in using reference databases without or with minor modification. Users only need to provide the database in FASTA format, or use the Minimap2 index format for faster loading (optional).

KEY FEATURES
- **Automatic marker identification**: a single batched pre-flight job identifies the amplicon type (16S / 18S / ITS / CO1) directly from raw reads before processing begins. Each sample's result is written as a `{sample}_marker.json` file (including a `reference` key naming the database family to use downstream).
- **Runtime reference resolution**: deblur, mappy, and taxonomy extraction each look up their marker-specific database at runtime from the sample's `reference` key — no need to pre-declare references per sample.
- Multi-marker support: 16S, 18S, ITS, and CO1 in a single pipeline
- Accurate taxonomic profiling using custom, marker-specific databases
- **Scales to 5k+ samples per batch**: marker identification runs as one job (the multi-GB minimap2 index is built once per batch, not per sample), and no pipeline step ever expands a per-sample file list onto the command line (avoids `Argument list too long` at scale)
- Quality control and denoising with QIIME2 Deblur
- Fast alignment with Minimap2/Mappy
- Soft-fail system: samples that fail at any step are logged and skipped gracefully — the pipeline continues for all remaining samples. A sample whose marker is not a confident `OK` gets an empty `reference` and soft-fails downstream.
- **Flexible result archiving**: optionally zip final results, selected intermediates, or the entire run during cleanup (`--archive-result`, `--archive-intermediate`, `--archive-all`)
- **Re-map against a different database without re-denoising** (`--resume`): re-run only the alignment/taxonomy half on an existing run's Deblur outputs — no QIIME2 step, no raw reads. Everything needed sits in one directory (`4_qiime/`), which cleanup now keeps, so **any** finished run can be re-mapped later; each resume writes its own run directory, leaving the original intact for comparison. See [Resuming a run](#resuming-a-run-with-a-different-database)
- **Any compatible reference database**: databases are resolved at runtime from filename patterns, so swapping in GreenGenes2, MFD, PR2, UNITE, MIDORI2 or a custom FASTA needs no pipeline change (the separate `--gg2` variant was removed in v1.2.2)
- Comprehensive per-sample SQLite logging and metadata generation

## How to use
Wagtail is built on Snakemake so executing the tool should be based on how Snakemake is executed. Make sure Snakemake is installed in the system before using it.
Please check [Snakemake documentation](https://snakemake.readthedocs.io/en/stable/index.html) for further reading on Snakemake execution.

### Quick run (TL;DR)

Run every command from the Wagtail root directory. `wagtail.py` passes any flag it does not know straight to Snakemake, so `-c 8`, `--use-conda` and `-n` (dry run) all work. Details for each mode are further down.

```bash
# 0. One-time setup: create the folders, put the databases in database/, then check them
mkdir -p database run
python wagtail.py --check-db                 # or: --check-db --amplicon 16S
python wagtail.py --list-db                  # show which file is used for what

# 1. Try the bundled Zymo example (16S). data/zymo_filemap.txt holds absolute
#    paths from the author's machine, so point them at your copy first.
sed -i "s#\S*/data/Zymo/#$PWD/data/Zymo/#" data/zymo_filemap.txt
python wagtail.py --amplicon 16S --use-conda -c 8 --configfile config.yaml

# 2. Your own data: set run_name, sample_list and file_map in config.yaml, then
python wagtail.py --use-conda -c 8 --configfile config.yaml -n     # dry run: list the jobs only
python wagtail.py --use-conda -c 8 --configfile config.yaml        # auto-detect the marker per sample
python wagtail.py --amplicon ITS --use-conda -c 8 --configfile config.yaml   # force one marker

# 3. Re-map a finished run against a new database (no re-denoising, writes a NEW run)
python wagtail.py --resume --from-run my_run --run-name my_run_gg2 \
    --amplicon 16S --use-conda -c 8 --configfile config.yaml

# 4. Archive during cleanup (combine as needed)
python wagtail.py --archive-result --use-conda -c 8 --configfile config.yaml        # zip 0_, 6_, 7_
python wagtail.py --archive-intermediate 4 --delete-4 --use-conda -c 8 --configfile config.yaml  # zip, then drop 4_qiime/

# 5. Large datasets: split into batches and run locally or on the cluster (mqsub)
python batch_run_wagtail.py -a samples.txt -b 500 -o batches -l batches.log \
    -f file_map.txt -p wagtail.py -r my_project --execution-mode cluster -c 16 -m 32 -t 72

python wagtail.py --version
```

Results land in `run/<run_name>/`: taxonomy profiles in `6_condensed_wagtail/`, metadata in `7_metadata/`, and the per-sample SQLite log in `0_logs_wagtail/`.

### Prerequisites
- Snakemake installed
- Conda/Mamba for environment management
- Reference databases in FASTA format (see Database Setup below)

### Database Setup

Wagtail v1.2 requires marker-specific databases placed in the `database/` directory. Databases are resolved by filename prefix, so each file must start with the marker name. Resolution now happens at **runtime** (per sample, by `bin/resolve_reference.py`) based on the marker recorded in `{sample}_marker.json`.

**Marker identification databases** (used by the `marker_id` pre-flight step — all four are required):

| Marker | Filename pattern | Example |
|--------|-----------------|---------|
| 16S | `16S_database*` | `16S_database_MFD_NR987.fasta.gz` |
| 18S | `18S_database*` | `18S_database_pr2_v5.fasta.gz` |
| ITS | `ITS_database*` | `ITS_database_sh_refs_qiime.fasta.gz` |
| CO1 | `CO1_database*` | `CO1_database_MIDORI2_CO1.fasta.gz` |

**Deblur reference databases** (used during denoising — required for non-16S markers only; 16S uses QIIME2's built-in reference):

| Marker | Filename pattern | Example |
|--------|-----------------|---------|
| 18S | `18S_deblur*` | `18S_deblur_pr2.fasta.gz` |
| ITS | `ITS_deblur*` | `ITS_deblur_sh_refs.fasta.gz` |
| CO1 | `CO1_deblur*` | `CO1_deblur_MIDORI2.fasta.gz` |

**Taxonomy databases** (used to assign taxonomic labels — one per marker):

| Marker | Filename pattern | Example |
|--------|-----------------|---------|
| 16S | `16S_taxonomy*` | `16S_taxonomy_MFD.fasta.gz` |
| 18S | `18S_taxonomy*` | `18S_taxonomy_pr2.fasta.gz` |
| ITS | `ITS_taxonomy*` | `ITS_taxonomy_sh_refs.fasta.gz` |
| CO1 | `CO1_taxonomy*` | `CO1_taxonomy_MIDORI2.fasta.gz` |

> [!IMPORTANT]
> Each pattern must match **exactly one file** in the `database/` directory.
> Feature IDs must match those in the corresponding `(marker)_database*` file.

> [!TIP]
> Pre-edited databases tested with Wagtail 1.2.0 are archived at
> [10.5281/zenodo.21817761](https://doi.org/10.5281/zenodo.21817761).
> To check and adapt your own database, see
> [`edit_db_wagtail.ipynb`](edit_db_wagtail.ipynb).

> [!TIP]
> **Faster `mappy`: use a prebuilt index.** Given a FASTA, `mappy` rebuilds the
> minimap2 index for every sample. A `{marker}_database*.mmi` built once with the
> same `sr` preset gives identical alignments and loads in seconds. Put it in
> `database/` **instead of** the FASTA (both together match the pattern twice):
> ```bash
> python -c "import mappy; mappy.Aligner('16S_database.fasta.gz', preset='sr', fn_idx_out='16S_database.mmi')"
> ```
> In auto-detect mode `marker_id` loads the same file and cannot apply its own
> smaller minimizer window (`w=19`) to a prebuilt index, so its memory use rises.

#### Taxonomy file format

Taxonomy reference files (`*_taxonomy*`) must be **uncompressed, tab-separated** files with two columns: feature ID and semicolon-delimited taxonomy string. No header row.

**Amplicon markers (16S, 18S, CO1)** — 7 core levels with `d__` or `k__` prefix notation:
```
FLASV1.1346	d__Bacteria; p__Actinobacteriota; c__Actinobacteria; o__Propionibacteriales; f__Propionibacteriaceae; g__Cutibacterium; s__Cutibacterium_acnes
FLASV2.1310	d__Bacteria; p__Proteobacteria; c__Alphaproteobacteria; o__Rhizobiales; f__Xanthobacteraceae; g__Bradyrhizobium; s__MFD_s_2
FLASV3.1372	d__Bacteria; p__Firmicutes; c__Bacilli; o__Bacillales; f__Bacillaceae; g__Bacillus; s__MFD_s_3
```

**ITS (UNITE)** — 7 core levels starting with `k__` plus an optional `sh__` (species hypothesis; added by [UNITE](https://unite.ut.ee/index.php#main)) rank:
```
SH1227328.10FU_MT153946_refs	k__Fungi; p__Ascomycota; c__Dothideomycetes; o__Abrothallales; f__Abrothallaceae; g__Abrothallus; s__Abrothallus_subhalei; sh__SH1227328.10FU
SH1227742.10FU_JN206177_refs	k__Fungi; p__Mucoromycota; c__Mucoromycetes; o__Mucorales; f__Mucoraceae; g__Mucor; s__Mucor_inaequisporus; sh__SH1227742.10FU
SH1232203.10FU_KY102517_refs	k__Fungi; p__Ascomycota; c__Saccharomycetes; o__Saccharomycetales; f__Saccharomycetales_fam_Incertae_sedis; g__Candida; s__Candida_vrieseae; sh__SH1232203.10FU
```

`--check-db` reports the `sh__` rank explicitly in the level summary, e.g.:
```
Rows: 96606  |  Levels: 8 levels (7 core + sh__)
Optional ranks present: sh__ (e.g. UNITE species hypothesis)
✓ PASS — all 96606 rows OK
```

#### Creating deblur reference `.qza` files

The deblur reference databases for non-16S markers must be QIIME2 artifacts (`.qza`). Create them from a plain FASTA file using the standard [QIIME2](https://docs.qiime2.org/2024.10/tutorials/importing/) import command, for example:

```bash
qiime tools import \
    --type 'FeatureData[Sequence]' \
    --input-path  18S_reference.fasta \
    --output-path 18S_deblur_pr2.qza
```

Place the resulting `.qza` files in the `database/` directory. The filenames must match the `{marker}_deblur*` pattern (e.g. `18S_deblur_pr2.qza`). 16S does not need a deblur reference. QIIME2 [q2-deblur](https://library.qiime2.org/plugins/qiime2/q2-deblur/overview) `denoise-16S` uses a built-in reference automatically.

### Input

Wagtail needs 4 kinds of inputs to work:
1. **Databases** — see Database Setup above.
2. **Input data** in `fastq` / `fastq.gz` format. Wagtail only needs the first (forward) read and does not support paired-end. If your data is paired-end, use the forward read only.
3. **file_map** — a headerless 2-column TSV: accession in column 1, absolute path to the FASTQ file in column 2:
   ```
   sample001    /absolute/path/to/sample001.fastq.gz
   sample002    /absolute/path/to/sample002.fastq.gz
   ```
4. **sample_list** — a plain text file with one accession per line. The accessions must match those in the file_map.

> [!NOTE]
> A `--resume` run needs a different input set — no FASTQs and no file_map, just a finished run's `4_qiime/` directory plus a database and the sample list. See [Resuming a run](#resuming-a-run-with-a-different-database).

### Directories

In the Wagtail directory, you will have several directories:
1. `bin/` — Python scripts that implement Wagtail functionality
2. `pipeline/` — the Snakemake files (`wagtail.smk`, `wagtail_resume.smk` for [resuming](#resuming-a-run-with-a-different-database), and `common.smk` with the rules both share), shared bash helpers (`wagtail_functions.sh`), and the `envs/` directory with conda environment definitions. The run configuration, `config.yaml`, sits in the Wagtail root directory.
3. `test/` — unit tests for Wagtail scripts and test data
4. `data/` — example input data, filemap, and sample list

Users should create the following empty directories before the first run:
1. `database/` — to hold the reference databases
2. `run/` — to receive pipeline outputs

### Pipeline overview

`marker_id` runs **once for the whole sample list** (a single batched job). Every step after it runs **per sample**:

```
marker_id (batched, once)
    │  writes {sample}_marker.json for every sample + a marker_id.done sentinel
    ▼
marker_log → manifest → import_and_qc → deblur
                                           ↓
                              ┌────────────┴──────────────┐
                           export_all                 qiime_stats
                           ↙         ↘                    ↓
                        mappy     (table_edit)      (qc + deblur stats)
                          ↓            ↓                  ↓
                          │       extract_taxonomy   metadata_creation
                          └──── (mappy metadata) ──────────┘
                                       ↓
                                 gather_data → cleanup
```

Everything `export_all` and `qiime_stats` produce lands in a single stage-4
directory, `4_qiime/` — that directory is exactly what a `--resume` run needs
(see [Resuming a run](#resuming-a-run-with-a-different-database)):

```
4_qiime/
├── {sample}/dna-sequences.fasta          → mappy
├── {sample}/{sample}_table_edit.tsv      → extract_taxonomy
├── qc_stat/{sample}/stats.csv            → metadata_creation
└── deblur_stat/{sample}/stats.csv        → metadata_creation
```

| Step | Description |
|------|-------------|
| `marker_id` | **Batched, runs once for the whole sample list.** Sub-samples 1,000 reads per sample and competitively aligns against all four databases to identify the amplicon type. Loads each database once (the multi-GB minimap2 index is built once per batch, not per sample). Writes one `{sample}_marker.json` per sample plus a single `marker_id.done` sentinel. |
| `marker_log` | Lightweight per-sample step: reads `{sample}_marker.json` and records OK/FAIL into the per-sample SQLite log (under `marker_id`). Soft-fails samples whose marker is `AMBIGUOUS`/`UNKNOWN` or whose JSON is empty. |
| `manifest` | Creates a QIIME2-format sample manifest from the file_map. |
| `import_and_qc` | Imports the raw FASTQ into a QIIME2 artifact, then immediately quality-filters reads using `qiime quality-filter q-score`. The intermediate import artifact is kept in scratch space and never written to shared storage. |
| `deblur` | Denoises reads: `denoise-16S` for 16S samples (uses QIIME2's built-in reference), `denoise-other` with an explicit reference for 18S / ITS / CO1. The reference is resolved at runtime from `{sample}_marker.json`. Wall-time scales automatically with retries (4 h → 8 h → 12 h). |
| `export_all` | Exports representative ASV sequences as FASTA **and** converts the BIOM frequency table to the edited TSV in a single job, eliminating one scheduler round-trip per sample. Writes `4_qiime/{sample}/dna-sequences.fasta` and `4_qiime/{sample}/{sample}_table_edit.tsv`. The intermediate BIOM and raw converted table stay in scratch space (`TMPDIR`) — nothing downstream reads them. |
| `mappy` | Aligns representative sequences to the marker-specific alignment database (resolved at runtime from `{sample}_marker.json`). |
| `extract_taxonomy` | Combines alignment and frequency table into a condensed taxonomy profile, using the marker-specific taxonomy reference (resolved at runtime). |
| `qiime_stats` | Exports QC and deblur statistics out of the QIIME2 artifacts into `4_qiime/qc_stat/{sample}/stats.csv` and `4_qiime/deblur_stat/{sample}/stats.csv`. The two need separate subdirectories because `qiime tools export` always writes a file named `stats.csv`. |
| `metadata_creation` | Combines QC, deblur, and alignment metadata into a per-sample TSV. |
| `cleanup` | Merges all per-sample SQLite logs into one and combines per-sample metadata. Optionally archives results into `.zip` files (see [Archiving results](#archiving-results)), then removes intermediate directories. At scale it gathers per-sample inputs via directory globs / `find` rather than expanding them onto the command line. |

**Soft-fail behaviour**: if a sample fails at any step (e.g. low quality, wrong marker, OOM), the failure is recorded in a per-sample SQLite log. All downstream steps for that sample are skipped automatically, but the pipeline continues processing all other samples to completion.

#### Marker JSON format

`marker_id` writes one `{sample}_marker.json` per sample into `1_marker_id/`. Each key is a result field; the `reference` key names the database family to use downstream and is **only set when the marker call is a confident `OK`** — for `AMBIGUOUS`/`UNKNOWN` samples it is empty (`""`), which makes the sample soft-fail.

```json
{
  "status": "OK",
  "predicted_marker": "16S",
  "best_combined_score": "0.9500",
  "best_mean_identity": "0.9500",
  "best_hit_fraction": "1.000",
  "second_marker": "18S",
  "second_combined_score": "0.3200",
  "second_mean_identity": "0.3200",
  "second_hit_fraction": "0.050",
  "score_margin": "0.6300",
  "reference": "DB_16S"
}
```

At runtime, `deblur` / `mappy` / `extract_taxonomy` read this file via `bin/resolve_reference.py`, strip the `DB_` prefix (`DB_16S` → `16S`), and glob the database directory for the matching `{marker}_deblur*` / `{marker}_database*` / `{marker}_taxonomy*` file.

`marker_id` also writes a per-run summary table at `0_logs_wagtail/{run_name}_marker_summary.tsv` — one row per sample, tab-separated with a header:

```
sample      status   amplicon
SRR0000001  OK       16S
SRR0000002  FAIL     UNKNOWN
SRR0000003  OK       ITS
```

- `status`: `OK` (confident call), `FAIL` (AMBIGUOUS/UNKNOWN/missing marker), or `FORCED` (when `--amplicon` was used).
- `amplicon`: the predicted marker when `OK`, `UNKNOWN` when `FAIL`, or the forced marker when `FORCED` (in which case every row is `FORCED`). This file is kept after cleanup.

### Output structure

```
run/run_name/
├── 0_logs_wagtail/             # Execution logs, benchmarks, and SQLite logs
│   ├── marker_id_batch.log     # batched marker identification (one per run)
│   ├── {run_name}_marker_summary.tsv   # sample → status → amplicon table
│   └── {sample}/
│       ├── marker_log.log
│       ├── import_and_qc.log
│       ├── deblur.log
│       ├── export_all.log
│       └── *.benchmark.log
├── 4_qiime/                    # KEPT since v1.2.2 — the --resume bundle
│   ├── {sample}/
│   │   ├── dna-sequences.fasta        # rep-seq FASTA  → mappy
│   │   └── {sample}_table_edit.tsv    # edited table   → extract_taxonomy
│   ├── qc_stat/{sample}/stats.csv     # QC stats       → metadata_creation
│   └── deblur_stat/{sample}/stats.csv # Deblur stats   → metadata_creation
├── 6_condensed_wagtail/        # Taxonomy profiles per sample
│   └── {sample}_condensed.tsv
├── 7_metadata/                 # Sample metadata
│   ├── {sample}/
│   │   └── {sample}_metadata.tsv
│   └── {run_name}_full_metadata.tsv   # Combined metadata for all samples
└── {run_name}_log.sql                 # SQLite execution log
```

After cleanup, `1_marker_id/`, `2_qc_wagtail/`, `3_deblur_wagtail/` and `5_taxonomy_wagtail/` are gone — unless you archive them first with `--archive-intermediate` / `--archive-all` (see [Archiving results](#archiving-results)). **`4_qiime/` is kept**, so the run can be re-mapped against a different database later without re-running Deblur; `--delete-4` removes it too. Several intermediates never reach shared storage at all: the QIIME2 import artifact (previously `1_import_wagtail/`) and, since v1.2.2, the BIOM table and raw converted TSV (previously `4_table_wagtail/`) are written to per-sample scratch space (`TMPDIR`).

The full set of intermediate stages during a run:

| Stage | Holds | Needed by `--resume`? |
|-------|-------|----------------------|
| `1_marker_id/`, `1_marker_logged/`, `1_manifest/` | marker JSONs, log sentinels, QIIME2 manifests | no (regenerated) |
| `2_qc_wagtail/` | `{sample}-filtered.qza`, `{sample}-qc-stats.qza` | no |
| `3_deblur_wagtail/` | `{sample}-rep-seqs.qza`, `-table.qza`, `-deblur-stats.qza` | no |
| **`4_qiime/`** | **rep-seq FASTA, edited table TSV, QC + deblur `stats.csv`** | **yes — kept by default; this is the whole resume bundle** |
| `5_taxonomy_wagtail/` | `{sample}_alignment.tsv`, `{sample}_metadata.tsv` from `mappy` | no (regenerated against the new database) |

Stage 4 is a single directory containing exactly the resume inputs and nothing else, so `--archive-intermediate 4` zips precisely what a later re-map needs.

### Key output files
- `{sample}_condensed.tsv` — taxonomic profile with abundances for one sample
- `{run_name}_full_metadata.tsv` — combined metadata for all samples in the run
- `{run_name}_marker_summary.tsv` — sample → status → amplicon table from marker identification
- `{run_name}_log.sql` — SQLite database with per-sample execution status for every pipeline step
- `4_qiime/` — retained inputs for [resuming this run](#resuming-a-run-with-a-different-database) against another database

### Executing Wagtail

Check `config.yaml` before running:

```yaml
run_name: "my_analysis"
sample_list: "/absolute/path/to/sample_list.txt"
file_map: "/absolute/path/to/file_map.txt"
```

Optional deblur speed limits, both off unless set:

```yaml
deblur_max_trim_length: 250   # cap the trim length (default: average read length - 10)
deblur_timeout_hours: 6       # fail a sample at deblur if it runs longer than this
```

Deblur's runtime grows with the number of unique reads. Long trims keep the error-prone read ends, which turn each true sequence into many uniques, so capping the trim length is the biggest lever. It changes the ASV length, so use the same value across runs you compare. The timeout does not change any sample that finishes in time; a sample that hits it is logged as FAILED at `deblur`.

#### `wagtail.py` flags

`wagtail.py` consumes the flags below and forwards **everything else verbatim to Snakemake**, so `-c 8`, `--use-conda`, `-n` (dry run), `-p` (print shell commands), `-r` (explain why each job runs) and friends all work as usual.

| Flag | Applies to | Description |
|------|-----------|-------------|
| `--amplicon 16S\|18S\|ITS\|CO1` | both | Force one amplicon, skipping auto-detection. **Required** with `--resume`. |
| `--run-name NAME` | both | Override `run_name` from the config file — i.e. where results are written. |
| `--resume` | — | Run the second half only, against a different database. See [Resuming a run](#resuming-a-run-with-a-different-database). |
| `--from-run NAME` | resume | **Required** with `--resume`: the finished run whose `4_qiime/` is read. Must differ from the output run. |
| `--previous-metadata PATH` | resume | Override the auto-detected source metadata for the QC/Deblur columns. Rarely needed. |
| `--delete-4` | normal run | Let cleanup delete `4_qiime/` too. The run can then no longer be resumed. |
| `--archive-result` | both | Zip `0_`, `6_`, `7_` → `{run_name}_final_results.zip` |
| `--archive-intermediate N` | both | Zip the listed intermediate stages (`all`, or any of `1`–`5`) → `{run_name}_intermediate.zip` |
| `--archive-all` | both | Zip everything (`0_`–`7_`) → `{run_name}_all_results.zip` |
| `--db-dir PATH` | both | Use a database directory other than `database/`. |
| `--check-db` | — | Validate databases and exit. See [Check databases](#check-databases---check-db). |
| `--list-db` | — | List detected database files and exit. |
| `--version` | — | Print the Wagtail version and exit. |

Flags override the config file, so `source_run:`, `amplicon:`, `previous_metadata:` and `delete_4:` can equally live in `config.yaml`.

#### Single run (no batching)

**STEP 1: PREPARE INPUT FILES**

Create a file map (`file_map.txt`):
```
sample001    /absolute/path/to/sample001.fastq.gz
sample002    /absolute/path/to/sample002.fastq.gz
```

Create a sample list (`sample_list.txt`):
```
sample001
sample002
```

> [!WARNING]
> deblur cannot work with sample names that contain underscores, make sure to avoid underscores in the sample name.

**STEP 2: CONFIGURE**

Edit `config.yaml`:
```yaml
run_name: "my_analysis"
sample_list: "/path/to/sample_list.txt"
file_map: "/path/to/file_map.txt"
```

**STEP 3: RUN WAGTAIL**

Using the wrapper script (recommended):
```bash
python wagtail.py --use-conda -c 8 --configfile config.yaml
```

Or directly with Snakemake:
```bash
snakemake --use-conda -c 8 -s pipeline/wagtail.smk --configfile config.yaml
```

**STEP 4: CHECK RESULTS**

Results will be in `run/my_analysis/`:
```
0_logs_wagtail/[run_name]_log.sql          # full execution log
6_condensed_wagtail/                       # taxonomy profiles per sample
7_metadata/                                # metadata and combined results
```
(`1_marker_id/` holds the per-sample `{sample}_marker.json` files during the run, but is removed during cleanup unless archived.)

If it is the first time you execute Wagtail, Snakemake will create the conda environments automatically, which may take a few minutes depending on your internet speed and system.

#### Archiving results

By default, `cleanup` deletes `1_marker_id/`, `2_qc_wagtail/`, `3_deblur_wagtail/` and `5_taxonomy_wagtail/`, and **keeps `4_qiime/`** along with the final outputs (`0_logs_wagtail/`, `6_condensed_wagtail/`, `7_metadata/`). Stage 4 is the `--resume` bundle, so keeping it means any finished run can be re-mapped against a different database later without having planned for it. Pass `--delete-4` to remove it too — leaner runs, but that run can no longer be resumed without re-running Deblur.

You can additionally bundle outputs into `.zip` archives; archiving happens during cleanup, before anything is deleted.

| Flag | What it archives | Output file |
|------|------------------|-------------|
| `--archive-result` | Final results: the `0_`, `6_`, and `7_` directories | `{run_name}_final_results.zip` |
| `--archive-intermediate all` | All intermediates (`1_`–`5_`) | `{run_name}_intermediate.zip` |
| `--archive-intermediate 4` | Stage 4 only (`4_qiime/`) — the `--resume` bundle | `{run_name}_intermediate.zip` |
| `--archive-intermediate 1,3,5` | Only the listed intermediate stages (any of `1`–`5`; comma- or space-separated) | `{run_name}_intermediate.zip` |
| `--archive-all` | Everything (`0_` through `7_`) | `{run_name}_all_results.zip` |

The flags can be combined, and the `.zip` files are written into the run directory (`run/run_name/`). Examples:

```bash
# Keep a zipped copy of the final results
python wagtail.py --archive-result --use-conda -c 8 --configfile config.yaml

# Zip the resume bundle as well as keeping it on disk
python wagtail.py --archive-intermediate 4 --use-conda -c 8 --configfile config.yaml

# Lean run: zip stage 4, then delete it (no resume later without re-running Deblur)
python wagtail.py --archive-intermediate 4 --delete-4 --use-conda -c 8 --configfile config.yaml

# Archive selected intermediates (stages 1, 3 and 5) before they are deleted
python wagtail.py --archive-intermediate 1,3,5 --use-conda -c 8 --configfile config.yaml

# Archive the entire run into one zip
python wagtail.py --archive-all --use-conda -c 8 --configfile config.yaml
```

> Note: the `--archive-*` flags are handled by `wagtail.py`; they are not available when invoking `snakemake` directly.

#### Resuming a run with a different database

Denoising is the expensive part of Wagtail; alignment and taxonomy assignment are cheap by comparison. `--resume` re-runs **only the second half** — `mappy → extract_taxonomy → metadata_creation → cleanup` — on the Deblur outputs of an existing run, so you can swap the reference database and get new taxonomy profiles without touching the raw reads or QIIME2. It uses `pipeline/wagtail_resume.smk` and needs no `file_map` and no QIIME2 environment.

A resume **reads one run and writes another**:

```
run/zymo/4_qiime/   ──read──▶   resume   ──write──▶   run/zymo_gg2/
   (--from-run)                                        (--run-name)
```

The source run is never modified, so the original taxonomy profiles survive and you can compare databases side by side. The two names must differ: pointing both at one directory is what makes Snakemake find the original `6_`/`7_`/`0_` outputs already present and report *"nothing to be done"*. Both `wagtail.py` and the Snakefile refuse that up front.

```
prepare_markers → mappy → extract_taxonomy ──┐
                    └───→ metadata_creation ──┴→ gather_data → cleanup
```

**Inputs.** Everything required lives in the source run's **`4_qiime/`** directory. For every sample in `sample_list`, under `run/<from-run>/`:

| | Path | Used by | Produced in the source run by |
|---|---|---|---|
| required | `4_qiime/{sample}/dna-sequences.fasta` | `mappy` | `export_all` |
| required | `4_qiime/{sample}/{sample}_table_edit.tsv` | `extract_taxonomy` | `export_all` |
| auto | `7_metadata/{from-run}_full_metadata.tsv` | `metadata_creation` | `cleanup` |

Nothing in the resume pipeline can produce these. Since v1.2.2 cleanup keeps `4_qiime/`, so any finished run is resumable; older runs need it unpacked from `<run>_intermediate.zip`, and a run cleaned with `--delete-4` cannot be resumed. The Snakefile checks for the directory and says so at parse time rather than failing per sample.

Also required:

- `--from-run NAME` — the finished run to read. Results go to `--run-name` (or `run_name:` in the config), which must differ.
- `--amplicon 16S|18S|ITS|CO1` — **mandatory**. A resume always follows a completed run, so the amplicon is known; there is no auto-detection and `all` is rejected. `prepare_markers` writes a forced `{sample}_marker.json` for every sample from this value.
- `database/` must contain **exactly one** `{amplicon}_database*` file and **exactly one** `{amplicon}_taxonomy*` file. If the old and new databases are both present, reference resolution finds two matches and every sample soft-fails at `mappy` (or at `extract_taxonomy` for a duplicated taxonomy file). Move the old one out and confirm with `python wagtail.py --check-db --amplicon 16S`.

**Metadata needs no flag.** The source run's `7_metadata/<from-run>_full_metadata.tsv` is picked up automatically when present. Its QC and Deblur columns are recovered per sample and joined to the new alignment statistics; the old mapping columns (`total reads`, `mapped reads`, `unmapped reads`, `mapping percentage`, `average mapq`) are replaced. When it is absent, `7_metadata/` holds mapping statistics only — the taxonomy profiles in `6_condensed_wagtail/` are identical either way. `--previous-metadata PATH` overrides the default if you want a different run's columns.

**Cleanup is unremarkable.** The output run contains only this resume's own products, so cleanup deletes `1_`–`5_` there exactly as the main pipeline does. The source run's `4_qiime/` is in a different directory and is never touched, so you can resume the same source as many times as you like.

```bash
# Re-map run "zymo" with a new 16S database -> results in run/zymo_gg2/
python wagtail.py --resume --from-run zymo --run-name zymo_gg2 \
    --amplicon 16S --use-conda -c 8 --configfile config.yaml

# Same source again with a third database -> run/zymo_mfd/, both earlier runs intact
python wagtail.py --resume --from-run zymo --run-name zymo_mfd \
    --amplicon 16S --use-conda -c 8 --configfile config.yaml

# Take the QC/Deblur columns from somewhere other than the source run
python wagtail.py --resume --from-run zymo --run-name zymo_gg2 --amplicon 16S \
    --previous-metadata /path/to/other/7_metadata/other_full_metadata.tsv \
    --use-conda -c 8 --configfile config.yaml
```

`config.yaml` needs only `sample_list` and a `run_name` (`file_map` is ignored). `source_run:`, `amplicon:` and `previous_metadata:` may be set there instead of on the command line; the flags override the file.

> [!TIP]
> Because each resume writes its own run directory, there is no `--forceall` dance and no risk of overwriting an earlier result. Name the output after the database (`zymo_gg2`, `zymo_mfd`) and the runs sit side by side for comparison.

> [!NOTE]
> A sample that failed Deblur in the source run has an empty `dna-sequences.fasta`; `mappy` detects this and soft-fails it, so it ends up in the SQLite log as `FAILED` at `mappy` rather than crashing the run. Samples missing from the previous metadata get empty QC/Deblur columns (the combined table stays rectangular).

#### Batch processing

`batch_run_wagtail.py` splits a large accession list into fixed-size batches, writes a per-batch `config_batch_NNN.yaml`, and runs Wagtail on each batch — locally or by submitting to a cluster with `mqsub`. Each batch runs as its own Wagtail run named `<run_name_prefix>_batch_NNN`, with outputs under `run/<run_name_prefix>_batch_NNN/`.

**WHEN TO USE BATCH PROCESSING**
- Large datasets (>1000 samples)
- Cluster computing environments (e.g. QUT Aqua)
- Need to pick up interrupted runs where they left off (this is Snakemake's incremental re-run; it is distinct from `--resume`, which re-maps a finished run against a new database)
- Want to process samples in manageable chunks

**STEP 1: PREPARE SAMPLE NAME/ACCESSION LIST**

Create a text file with one sample name/accession per line. Every accession must have a matching entry in your `file_map`:
```
SRR12345678
SRR12345679
SRR12345680
```

**STEP 2: RUN BATCH SCRIPT**

`-p` points at the **Wagtail wrapper** (`wagtail.py`); the script passes the Snakemake flags through it.

Local execution (testing/small datasets):
```bash
python batch_run_wagtail.py \
  -a accession_list.txt \
  -b 100 \
  -o /path/to/output \
  -l batch_log.log \
  -f /path/to/file_map.txt \
  -p /path/to/wagtail.py \
  -r "my_batch_run" \
  --execution-mode local \
  -c 4 -m 8
```

Cluster execution (production, submits each batch with `mqsub`):
```bash
python batch_run_wagtail.py \
  -a accession_list.txt \
  -b 1000 \
  -o /path/to/output \
  -l batch_log.log \
  -f /path/to/file_map.txt \
  -p /path/to/wagtail.py \
  -r "my_batch_run" \
  --execution-mode cluster \
  -c 8 -m 16 -t 48
```

Add `--amplicon 16S` (or `18S`/`ITS`/`CO1`) to force every batch to one amplicon type (skips auto-detection), and `--conda-prefix /path/to/envs` to reuse a shared conda environment directory across batches.

**STEP 3: MONITOR PROGRESS**
```bash
tail -f batch_log.log
ls output_dir/batch_*_run_status.txt
```

**RESUMING & COMPLETION TRACKING**

Re-running the **same command** is safe and resumes where it left off. A batch is treated as **complete only when the pipeline's own `cleanup_done.txt` sentinel exists** (`run/<run_name>/0_logs_wagtail/cleanup_done.txt`) — not merely because a cluster job was submitted or left the queue. On re-run:

- **Completed** batches (sentinel present, or status file `EXITCODE=0`) are skipped.
- **Incomplete** cluster batches (submitted but no sentinel — e.g. the job failed or was killed) are **re-submitted**.
- **Sample-level failures** (`EXITCODE=1`) are **not** retried automatically, to avoid looping on bad input. To force a rerun, delete that batch's `batch_NNN_run_status.txt`.

> Tip: because completion is confirmed via `cleanup_done.txt`, a flaky `qstat`/`mqsub` no longer makes the script falsely mark a batch "done".

Resume a specific batch range (directory mode reuses the `batch_*.txt` files already written to the output dir):
```bash
python batch_run_wagtail.py \
  -i /path/to/existing/batches \
  -o /path/to/output -l batch_log.log \
  -f /path/to/file_map.txt -p /path/to/wagtail.py \
  -r "my_batch_run" \
  --execution-mode cluster \
  --start-batch 5 --end-batch 10 \
  -c 8 -m 16 -t 48
```

#### Generate batch files only (`--batch-make`)

For very large runs it is often better to launch each batch independently (e.g. one `tmux` window or one `mqsub` per batch) than to keep a single long-lived "manager" process alive — that manager can itself hit the cluster wall-time limit. `--batch-make` writes the `batch_NNN.txt` + `config_batch_NNN.yaml` files and **prints a ready-to-paste Snakemake command for each batch**, then exits without running anything:

```bash
python batch_run_wagtail.py \
  -a accession_list.txt -b 1000 \
  -o /path/to/output \
  -f /path/to/file_map.txt \
  -p /path/to/wagtail.py \
  -r "my_batch_run" \
  --batch-make
```

(`-l`/`--log_file` and a live run are not required in this mode.) Copy each printed command into its own window/job to run the batches in parallel.

**BATCH SCRIPT OPTIONS**

| Flag | Description |
|------|-------------|
| `-a, --acc_list_file FILE` | Accession list (CSV input mode). Mutually exclusive with `-i`. |
| `-i, --input_dir DIR` | Directory of existing `batch_*.txt` files (resume/directory mode). |
| `-o, --output_dir DIR` | **(required)** Where batch files, configs, and status files are written. |
| `-l, --log_file FILE` | Run log. Required unless `--batch-make`. |
| `-f, --file_map FILE` | **(required)** Shared file map for all batches. |
| `-p, --pipeline FILE` | Path to `wagtail.py`. Required unless `--batch-make`. |
| `-r, --run_name_prefix STR` | **(required)** Run name prefix; each batch becomes `<prefix>_batch_NNN`. |
| `-b, --batch_size N` | Samples per batch (CSV mode, default 5000). |
| `-c, --request_cores N` | Cores per batch job (default 4). |
| `-m, --request_mem N` | Memory in GB per batch job (default 8). |
| `-t, --request_hours N` | Wall-time hours per batch job, cluster mode (default 48). |
| `-w, --max_workers N` | Batches to run in parallel (default 1 = sequential; recommended for queues). |
| `--execution-mode local\|cluster` | Run locally or submit via `mqsub` (default local). |
| `--amplicon 16S\|18S\|ITS\|CO1` | Force all batches to one amplicon (default: auto-detect). |
| `--conda-prefix DIR` | Shared conda env prefix passed to Snakemake. |
| `--group-components N` | Max per-sample chains merged into one Snakemake `wagtail` group job (`--group-components wagtail=N`, default 30). Keep modest — see note below. |
| `--randomize` | Shuffle accessions before batching (CSV mode). |
| `--random-seed N` | Seed for reproducible shuffling (pin this when resuming a randomized run). |
| `--start-batch N` / `--end-batch N` | Process only an inclusive batch-number range. |
| `--wait-time N` | Seconds between cluster job-status checks (default 30). |
| `--batch-make` | Only create batch/config files and print per-batch commands, then exit. |

> When `--randomize` is used without `--random-seed`, the batching is non-reproducible — pin a seed if you intend to resume the run later, otherwise re-running will reshuffle and the script will warn that batch files changed.

> **`--group-components` and `Argument list too long`.** Each Snakemake `wagtail` group job re-invokes Snakemake with one explicit target per (rule × sample) in the group, so the cluster submit command grows with the group size. Too large a group overflows the OS command-line limit and the run dies at submission with `OSError: [Errno 7] Argument list too long: '/bin/sh'` (often only on a cold run — a rerun has fewer pending samples, packs smaller groups, and slips under the limit). The default `30` leaves wide headroom. If you hit this error, lower `--group-components` (and/or `-b`); raise it only if your group jobscripts stay well under ~128 KB (`sed -n '3p' .snakemake/tmp*/snakejob.*wagtail*.sh | wc -c`).

#### Code examples

Minimal test run (3 samples locally):
```bash
python batch_run_wagtail.py \
  -a test_samples.txt -b 3 \
  -o test_output -l test.log \
  -f file_map.txt -p wagtail.py \
  -r "test_run" --execution-mode local \
  -c 2 -m 4
```

Production cluster run (10,000 samples in batches of 500, reproducible shuffle):
```bash
python batch_run_wagtail.py \
  -a large_dataset.txt -b 500 \
  -o production_output -l production.log \
  -f file_map.txt -p wagtail.py \
  -r "production_run" --execution-mode cluster \
  --randomize --random-seed 42 \
  -c 16 -m 32 -t 72
```

Resume an interrupted run from batch 10 (skips already-completed batches automatically):
```bash
python batch_run_wagtail.py \
  -i production_output \
  -o production_output -l production.log \
  -f file_map.txt -p wagtail.py \
  -r "production_run" \
  --execution-mode cluster --start-batch 10 \
  -c 16 -m 32 -t 72
```

### Execution result and logs

After successful execution, all results will be saved in `run/run_name/`. It will contain several directories:
1. `0_logs_wagtail/` — execution logs and benchmarks for each step; the merged SQLite database (`run_name_log.sql`) records the status of every sample at every step
2. `6_condensed_wagtail/` — taxonomy profile for each sample
3. `7_metadata/` — running metadata for each sample and a combined metadata file for all samples

Should the pipeline execution result in errors, the SQLite log at `0_logs_wagtail/run_name_log.sql` records exactly which sample failed at which step. The affected sample's downstream steps are skipped while all other samples continue normally.

### Database management

`wagtail.py` includes built-in commands for checking that all required database files are present and correctly formatted before running a batch. These are especially useful when setting up a new environment or adding a new marker.

#### Check databases (`--check-db`)

Scans the `database/` directory for all required files (identification, deblur reference, and taxonomy for each marker), verifies each file exists and is non-empty, and then runs the taxonomy format validator on any `.tsv` taxonomy files it finds.

```bash
python wagtail.py --check-db
```

Override the database directory:
```bash
python wagtail.py --check-db --db-dir /path/to/database
```

Example output:
```
Checking databases in: /path/to/database

  [16S] identification    OK  16S_database_MFD_NR987.fasta.gz
  [16S] deblur_ref        OK  (built-in QIIME2 reference)
  [16S] taxonomy          OK  16S_taxonomy_MFD_fixed.tsv
  [18S] identification    OK  18S_database_pr2_v5.fasta.gz
  [18S] deblur_ref        OK  18S_deblur_pr2.qza
  [18S] taxonomy          OK  18S_taxonomy_pr2_fixed.tsv
  ...

Validating taxonomy format (4 file(s))...
  ✓ PASS — all rows OK
  ...

======================================================================
  PASS — all databases present and taxonomy formats valid
======================================================================
```

Exit code 0 = all checks passed; exit code 1 = at least one problem found. This makes it suitable for use in pre-run CI or cluster submission scripts.

> **Note:** Taxonomy format validation only runs on uncompressed `.tsv` files. If your taxonomy database is in a compressed or non-TSV format, run `bin/check_db_taxonomy.py` directly.

#### List databases (`--list-db`)

Prints a formatted table of every database file detected in the `database/` directory without performing any validation. Useful for a quick sanity check before a run.

```bash
python wagtail.py --list-db
python wagtail.py --list-db --db-dir /path/to/database
```

Example output:
```
Database directory: /path/to/database

  Marker   Type             File
  ------   ----------------   --------------------------------------------------
  16S      identification   16S_database_MFD_NR987.fasta.gz
  16S      deblur_ref       (built-in QIIME2 reference)
  16S      taxonomy         16S_taxonomy_MFD_fixed.tsv
  18S      identification   18S_database_pr2_v5.fasta.gz
  18S      deblur_ref       18S_deblur_pr2.qza
  18S      taxonomy         18S_taxonomy_pr2_fixed.tsv
  ITS      identification   ITS_database_sh_refs.fasta.gz
  ...
```

#### Print version (`--version`)

```bash
python wagtail.py --version
# Wagtail 1.2.2
```

### Troubleshooting

**AMBIGUOUS marker result**\
If `1_marker_id/{sample}_marker.json` contains `"status": "AMBIGUOUS"`, the reads aligned to two databases with nearly identical scores. Check whether your sample is truly 16S/18S/ITS/CO1. The `score_margin` reported in the JSON indicates how close the top two hits were. AMBIGUOUS samples get an empty `reference` and soft-fail.

**UNKNOWN marker result**\
The best hit fraction was below the confidence threshold (default 0.60). The sample may not be a supported amplicon type, or the reads may be of very low quality.

**COMMON ISSUES**

1. "conda environment not found"\
   → First run takes time to create environments\
   → Ensure conda/mamba is properly installed

2. "No file matching pattern" errors\
   → Run `python wagtail.py --check-db` to get a clear report of what is missing\
   → Verify database filenames match the expected patterns (e.g. `16S_database*`)\
   → Each pattern must match exactly one file in `database/`

3. "File not found" or "Sample not in filemap"\
   → Check that all accessions in `sample_list.txt` have a matching entry in `file_map.txt`\
   → Verify file paths in the filemap are absolute and the files exist

4. Batch jobs fail / OOM\
   → Check cluster resource limits; the batched `marker_id` job requests ~10 GB in auto-detect mode\
   → `Argument list too long` at submission (`OSError: [Errno 7] … '/bin/sh'`) means a Snakemake `wagtail` **group job** packed too many samples, overflowing the cluster submit command. Lower `--group-components` (default 30) in `batch_run_wagtail.py`, and/or reduce `-b` batch size. (The pipeline's own rules no longer expand per-sample lists onto the command line in v1.2 — this limit is Snakemake's group submission, controlled by group size.)\
   → `deblur` wall-time scales automatically on retry (4 h → 8 h → 12 h); ensure `--restart-times 2` is set\
   → Reduce batch size (`-b` parameter)\
   → Check disk space in the output directory

5. Empty results\
   → Verify input FASTQ files are valid and non-empty\
   → Check the reference database format\
   → Review log files in `0_logs_wagtail/{sample}/`

**RESUME ISSUES**

6. `--resume` reports "Nothing to be done (all requested files are present and up to date)"\
   → The output run already holds finished `6_`/`7_`/`0_` results, so Snakemake has nothing to build. This happens when the resume reads and writes the *same* run.\
   → Give the output a new name: `--from-run zymo --run-name zymo_gg2`. v1.2.2 refuses the two being equal, so an up-to-date message now means the output run genuinely completed already — pick another `--run-name`, or add `--forceall` to redo it in place.\
   → `-r` (`--reason`) makes Snakemake print why each job is or is not scheduled.

7. `MissingInputException` on `mappy` for `4_qiime/{sample}/dna-sequences.fasta`\
   → Check *which run directory* the path names. If it is the **output** run, the resume is reading the wrong place — confirm `--from-run` is set and that the Snakefile in use is v1.2.2 (`grep -c source_dir pipeline/wagtail_resume.smk` should be non-zero).\
   → If it is the **source** run, that run's `4_qiime/` really is missing: it predates v1.2.2, or was cleaned with `--delete-4`. Unpack it from `{run_name}_intermediate.zip`, or re-run the first half.

8. Every sample soft-fails at `mappy` right after a database swap\
   → `resolve_reference.py` requires **exactly one** `{amplicon}_database*` in `database/`. With the old and new database both present it matches two, returns an empty reference, and each sample soft-fails. The reason is in `0_logs_wagtail/{sample}/mappy.log`.\
   → Move the old file out, then `python wagtail.py --check-db --amplicon 16S`.

9. Resumed metadata has only mapping columns\
   → The QC/Deblur columns come from the source run's `7_metadata/{from-run}_full_metadata.tsv`, which is picked up automatically when present. If that run was archived without `7_`, or the file was never produced, pass `--previous-metadata PATH` explicitly. Taxonomy profiles in `6_condensed_wagtail/` are unaffected either way.

GETTING HELP
1. Run `python wagtail.py --check-db` to verify all databases are present and correctly formatted
2. Check log files in `0_logs_wagtail/` and the SQLite run log
3. Review Snakemake documentation
4. Ensure all input files are properly formatted
5. Test with a small dataset first

### Tool limitations

Sequence data\
:white_check_mark: Single-end 16S amplicon (Illumina)\
:white_check_mark: Single-end 18S amplicon (Illumina)\
:white_check_mark: Single-end ITS amplicon (Illumina)\
:white_check_mark: Single-end CO1 amplicon (Illumina)\
:white_check_mark: Forward reads from paired-end data\
:x: Paired-end reads (use forward reads only)\
:x: Long-read sequencing (Nanopore, PacBio)\
:x: Whole genome shotgun data

Platform\
:x: Windows (Linux/Unix only)\
:white_check_mark: Linux with Conda/Mamba\
:white_check_mark: HPC clusters with job schedulers\
:white_check_mark: Local workstations

Database
- Tested with bacterial/archaeal 16S ([MFD](https://zenodo.org/records/17162544), [GreenGenes2](https://greengenes2.ucsd.edu/)), 18S [(PR2)](https://pr2-database.org/), ITS [(UNITE)](https://unite.ut.ee/index.php#main), and CO1 [(MIDORI2)](https://www.reference-midori.info/) databases.
- Custom databases must be in FASTA format (gzipped or plain).
- Filename must match the marker prefix pattern (e.g. `16S_database*`).
- No built-in database downloading or editing. User should procure and edit manually.

## Code development notice

This tool is created as part of a PhD project for analysing global amplicon datasets and integrating them into a machine learning model to understand the connection of global microbiome communities with their environment.\
As of v1.2, Wagtail has been tested with 16S (bacteria/archaea, MFD and GreenGenes2 databases), 18S (PR2), ITS (UNITE), and CO1 (MIDORI2) amplicon datasets.
