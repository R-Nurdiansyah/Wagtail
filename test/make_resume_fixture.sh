#!/usr/bin/env bash
# make_resume_fixture.sh — build a tiny, self-contained run directory to
# exercise pipeline/wagtail_resume.smk end-to-end WITHOUT a real database.
#
#   bash test/make_resume_fixture.sh [run_name]        (default: resume_smoke)
#
# Creates, under the Wagtail root:
#   run/<run_name>/4_qiime/<s>/dna-sequences.fasta   (S3 empty → soft-fail path)
#   run/<run_name>/4_qiime/<s>/<s>_table_edit.tsv
# where <run_name> is the SOURCE run; the resume writes to <run_name>_gg2.
#   database/16S_database_selfmap.fasta   ← test_data/dna-sequences.fasta, so the
#                                            reads map to themselves (100 %)
#   test/fixture_resume/sample_list.txt
#   test/fixture_resume/config.yaml
#   test/fixture_resume/previous_full_metadata.tsv   (S1, S2 present; S3 absent)
#
# then prints the commands to run. Refuses to touch database/ if a
# 16S_database* file is already there (it would make resolution ambiguous).

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUN_NAME="${1:-resume_smoke}"
TD="$ROOT/test/test_data"
FIX="$ROOT/test/fixture_resume"
RUN="$ROOT/run/$RUN_NAME"
DB="$ROOT/database"

# ── database: self-mapping reference ─────────────────────────────────────────
mkdir -p "$DB"
existing=$(ls "$DB"/16S_database* 2>/dev/null | grep -v selfmap || true)
if [[ -n "$existing" ]]; then
    echo "ERROR: $DB already holds a 16S_database* file:" >&2
    echo "  $existing" >&2
    echo "resolve_reference needs exactly one match. Move it aside for the smoke test," >&2
    echo "or run the smoke test in a scratch clone of the repo." >&2
    exit 1
fi
cp "$TD/dna-sequences.fasta" "$DB/16S_database_selfmap.fasta"

# ── run dir: 3 samples, S3 has an empty FASTA (failed deblur upstream) ───────
rm -rf "$RUN" "$FIX"
mkdir -p "$FIX"
for s in S1 S2 S3; do
    mkdir -p "$RUN/4_qiime/$s"
    if [[ "$s" == "S3" ]]; then
        : > "$RUN/4_qiime/$s/dna-sequences.fasta"
    else
        cp "$TD/dna-sequences.fasta" "$RUN/4_qiime/$s/dna-sequences.fasta"
    fi
    cp "$TD/test_table.tsv" "$RUN/4_qiime/$s/${s}_table_edit.tsv"
    echo "$s" >> "$FIX/sample_list.txt"
done

# ── previous full metadata: qc ⋈ deblur ⋈ (old) mappy; S3 deliberately absent ─
{
    printf 'sample-id\ttotal-input-reads\ttotal-retained-reads\tretained-reads-percentage\treads-raw\treads-deblur\ttotal reads\tmapped reads\tunmapped reads\tmapping percentage\taverage mapq\n'
    printf 'S1\t1000\t900\t90.0\t900\t400\t999\t1\t998\t0.1\t0.0\n'
    printf 'S2\t2000\t1800\t90.0\t1800\t800\t999\t1\t998\t0.1\t0.0\n'
} > "$FIX/previous_full_metadata.tsv"

# ── config ───────────────────────────────────────────────────────────────────
cat > "$FIX/config.yaml" <<EOF
run_name: "$RUN_NAME"
sample_list: "$FIX/sample_list.txt"
EOF

cat <<EOF

Fixture ready. SOURCE run: $RUN

# 1. Dry-run: DAG builds, inputs found under the SOURCE run, 3x each rule
cd "$ROOT"
python wagtail.py --resume --from-run $RUN_NAME --run-name ${RUN_NAME}_gg2 \\
    --amplicon 16S --configfile "$FIX/config.yaml" -n -p

# 2. Real local run -> writes run/${RUN_NAME}_gg2/, source run untouched.
#    previous_metadata is NOT passed: the source run has no full_metadata.tsv,
#    so metadata comes out mappy-only.
python wagtail.py --resume --from-run $RUN_NAME --run-name ${RUN_NAME}_gg2 \\
    --amplicon 16S --configfile "$FIX/config.yaml" --use-conda -c 3 -p

# 3. Same source, different output -> no --forceall needed, and run 2 survives
python wagtail.py --resume --from-run $RUN_NAME --run-name ${RUN_NAME}_mfd \\
    --amplicon 16S --configfile "$FIX/config.yaml" \\
    --previous-metadata "$FIX/previous_full_metadata.tsv" --use-conda -c 3 -p

# 4. The collision guard: reading and writing the same run must be refused
python wagtail.py --resume --from-run $RUN_NAME --run-name $RUN_NAME \\
    --amplicon 16S --configfile "$FIX/config.yaml" -n

# Clean up afterwards
rm -rf "$RUN" "${RUN}_gg2" "${RUN}_mfd" "$FIX" "$DB/16S_database_selfmap.fasta"
EOF
