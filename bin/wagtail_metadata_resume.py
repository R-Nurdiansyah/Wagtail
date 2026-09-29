#!/usr/bin/env python3
"""
wagtail_metadata_resume.py — per-sample running metadata for the RESUME pipeline.

The vanilla pipeline builds each sample's metadata as
    qc-stats  ⋈  deblur-stats  ⋈  mappy-metadata      (on 'sample-id')
via wagtail_metadata_meta_combine.py, which needs the QIIME2 qza exports.

On resume there is no QIIME2 step. Instead, the QC + deblur columns are
recovered from a PREVIOUS run's <run>_full_metadata.tsv (optional), and only
the mappy-derived columns are replaced with the values from the new database:

    previous row for <sample>  minus  (columns also present in new mappy file)
        ⋈  new mappy metadata                             (on 'sample-id')

Without --previous-metadata (or if the sample is absent from it) the output is
the new mappy metadata alone, so the taxonomy-only resume still yields a
complete 7_metadata/ tree for gather_data / cleanup.

Usage:
    python wagtail_metadata_resume.py \
        --mappy-file  5_taxonomy_wagtail/<s>/<s>_metadata.tsv \
        --sample      <s> \
        --output-path 7_metadata/<s> \
        [--previous-metadata /path/to/<old_run>_full_metadata.tsv]

Writes <output-path>/<sample>_metadata.tsv (tab-separated), matching the
vanilla naming so cleanup's concatenation is unchanged.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import polars as pl

KEY = "sample-id"


def build_metadata(mappy_file: str, sample: str, previous: str | None) -> pl.DataFrame:
    mappy = pl.read_csv(mappy_file, separator="\t", has_header=True)
    if KEY not in mappy.columns:
        raise ValueError(f"{mappy_file}: missing '{KEY}' column")

    if not previous:
        logging.info("no previous metadata given; writing mappy-only metadata for %s", sample)
        return mappy

    prev = pl.read_csv(previous, separator="\t", has_header=True,
                       infer_schema_length=10000)
    if KEY not in prev.columns:
        raise ValueError(f"{previous}: missing '{KEY}' column")

    prev = prev.with_columns(pl.col(KEY).cast(pl.Utf8))
    mappy = mappy.with_columns(pl.col(KEY).cast(pl.Utf8))

    # Columns the new mappy file supersedes; everything else in `prev` is kept.
    stale = [c for c in mappy.columns if c != KEY and c in prev.columns]
    kept_schema = prev.drop(stale).schema

    row = prev.filter(pl.col(KEY) == sample)
    if row.height == 0:
        # Keep the FULL previous schema (nulls for the unrecoverable columns) so
        # every per-sample file has identical columns — cleanup concatenates
        # bodies under the first file's header, so a narrower row would misalign.
        logging.warning("sample %s not found in %s; QC/deblur columns will be empty",
                        sample, previous)
        kept = pl.DataFrame({c: [sample] if c == KEY else [None] for c in kept_schema},
                            schema=kept_schema)
    else:
        if row.height > 1:
            logging.warning("sample %s appears %d times in %s; using the first row",
                            sample, row.height, previous)
            row = row.head(1)
        kept = row.drop(stale)
        logging.info("recovered %d QC/deblur column(s) for %s from %s; replaced %d mappy column(s)",
                     kept.width - 1, sample, previous, len(stale))

    return kept.join(mappy, on=KEY, how="inner")


def main() -> int:
    p = argparse.ArgumentParser(description="Build per-sample metadata on resume.")
    p.add_argument("--mappy-file",        required=True, help="<s>_metadata.tsv written by mappy_script.py")
    p.add_argument("--sample",            required=True, help="sample id (row key in the previous metadata)")
    p.add_argument("--output-path",       required=True, help="directory to write <sample>_metadata.tsv into")
    p.add_argument("--previous-metadata", default=None,
                   help="optional <run>_full_metadata.tsv from the vanilla run (QC/deblur columns source)")
    p.add_argument("--debug", action="store_true")
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args()

    level = logging.DEBUG if args.debug else logging.ERROR if args.quiet else logging.INFO
    logging.basicConfig(level=level, format="%(asctime)s %(levelname)s: %(message)s",
                        datefmt="%Y/%m/%d %I:%M:%S %p")

    out_dir = Path(args.output_path)
    out_dir.mkdir(parents=True, exist_ok=True)
    df = build_metadata(args.mappy_file, args.sample, args.previous_metadata)
    df.write_csv(out_dir / f"{args.sample}_metadata.tsv", separator="\t")
    return 0


if __name__ == "__main__":
    sys.exit(main())
