#!/usr/bin/env python
"""Check input files and report identified columns and event type distribution.

Usage:
  python historical/legacy/02_alternative_splicing/motif_enrichment/00_check_inputs.py \
    --event-table data/candidate_events_final.tsv \
    --gtf data/isoforms.gtf \
    --genome-fasta reference/GRCm39.primary_assembly.genome.fa \
    --output-dir data/motif_analysis/00_env
"""

from __future__ import annotations

import argparse
import os
import csv
import json
import logging
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

from utils_gtf_fasta import (
    EVENT_ID_RE,
    parse_event_id,
    parse_gtf_exons,
    chrom_sizes_from_fasta,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("check_inputs")


REQUIRED_EVENT_COLUMNS = {"event_id", "gene_id", "event_type"}
OPTIONAL_EVENT_COLUMNS = {
    "max_event_TPM", "mean_event_TPM", "median_event_TPM",
    "n_samples_event_TPM_ge_threshold", "pass_event_filter",
}
SUPPORTED_EVENT_TYPES = {"SE", "A3", "A5", "RI"}


def detect_sep(path: Path) -> str:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        sample = fh.read(4096)
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,")
        return dialect.delimiter
    except csv.Error:
        return "\t"


def check_event_table(path: Path) -> pd.DataFrame:
    """Load and validate the AS event table."""
    logger.info("Loading event table: %s", path)
    sep = detect_sep(path)
    df = pd.read_csv(path, sep=sep, low_memory=False)

    columns = set(df.columns)
    missing = REQUIRED_EVENT_COLUMNS - columns
    if missing:
        logger.error("Event table missing required columns: %s", sorted(missing))
        logger.info("Found columns: %s", sorted(columns))
        sys.exit(1)

    logger.info("Event table: %d rows, %d columns", len(df), len(columns))
    logger.info("Found columns: %s", sorted(columns))

    # Check for optional useful columns
    available_optional = OPTIONAL_EVENT_COLUMNS & columns
    if available_optional:
        logger.info("Available optional columns: %s", sorted(available_optional))
    missing_optional = OPTIONAL_EVENT_COLUMNS - columns
    if missing_optional:
        logger.info("Missing optional columns (will use defaults): %s", sorted(missing_optional))

    # Event type distribution
    etype_counts = df["event_type"].value_counts()
    logger.info("Event type distribution:")
    for etype, count in etype_counts.items():
        mark = " [supported]" if etype in SUPPORTED_EVENT_TYPES else " [will skip]"
        logger.info("  %s: %d%s", etype, count, mark)

    # Check event_id parsing
    parse_errors = 0
    for eid in df["event_id"].head(100):
        try:
            parse_event_id(eid)
        except ValueError as e:
            parse_errors += 1
            if parse_errors <= 5:
                logger.warning("Event ID parse error: %s", e)

    if parse_errors > 0:
        logger.warning("Total parse errors in first 100 IDs: %d", parse_errors)

    # Verify supported event types parse correctly
    supported = df[df["event_type"].isin(SUPPORTED_EVENT_TYPES)]
    logger.info("Supported events (SE/A3/A5/RI): %d", len(supported))

    # Show example event IDs
    for etype in sorted(SUPPORTED_EVENT_TYPES):
        subset = supported[supported["event_type"] == etype]
        if len(subset) > 0:
            example = subset["event_id"].iloc[0]
            parsed = parse_event_id(example)
            logger.info("Example %s: %s", etype, example)
            logger.info("  Parsed: gene=%s chrom=%s strand=%s coords=%s",
                        parsed["gene_id"], parsed["chrom"], parsed["strand"], parsed["coords"])

    return df


def check_gtf(path: Path) -> pd.DataFrame:
    """Load and validate the GTF file."""
    logger.info("Loading GTF: %s", path)
    df = parse_gtf_exons(path)

    logger.info("GTF exons: %d entries", len(df))
    logger.info("GTF columns: %s", sorted(df.columns))
    logger.info("Chromosomes: %s", sorted(df["chrom"].unique()))

    # Check gene_id format
    gene_ids = df["gene_id"].unique()
    logger.info("Unique genes in GTF: %d", len(gene_ids))

    # Show some gene_id examples
    examples = gene_ids[:10]
    logger.info("Example gene IDs: %s", list(examples))

    # Check for chr prefix consistency
    chrome_samples = df["chrom"].iloc[:100].tolist()
    has_chr = any("chr" in str(c) for c in chrome_samples)
    logger.info("Chromosome naming: has 'chr' prefix = %s", has_chr)

    return df


def check_genome(path: Path):
    """Validate the genome FASTA file."""
    logger.info("Checking genome FASTA: %s", path)
    if not path.exists():
        logger.error("Genome FASTA not found: %s", path)
        sys.exit(1)

    sizes = chrom_sizes_from_fasta(path)
    logger.info("Genome chromosomes: %d", len(sizes))
    # Show first 5 chromosomes
    for i, (chrom, size) in enumerate(sizes.items()):
        if i >= 5:
            break
        logger.info("  %s: %d bp", chrom, size)

    # Check for chr prefix
    has_chr = any("chr" in str(c) for c in list(sizes.keys())[:10])
    logger.info("Chromosome naming: has 'chr' prefix = %s", has_chr)

    return sizes


def check_chromosome_consistency(event_df: pd.DataFrame, gtf_df: pd.DataFrame,
                                  genome_sizes: dict) -> list[str]:
    """Check that chromosome names are consistent across inputs."""
    issues = []

    # Get chromosome names from events (from supported types)
    event_chroms = set()
    for eid in event_df[event_df["event_type"].isin(SUPPORTED_EVENT_TYPES)]["event_id"].head(1000):
        try:
            p = parse_event_id(eid)
            event_chroms.add(p["chrom"])
        except ValueError:
            pass

    gtf_chroms = set(gtf_df["chrom"].unique())
    genome_chroms = set(genome_sizes.keys())

    logger.info("Event chromosomes (sample): %s", sorted(event_chroms)[:10])
    logger.info("GTF chromosomes: %s", sorted(gtf_chroms)[:10])
    logger.info("Genome chromosomes: %s", sorted(genome_chroms)[:10])

    # Check overlap
    event_vs_genome = event_chroms & genome_chroms
    if not event_vs_genome:
        issues.append("No overlap between event chromosomes and genome chromosomes!")
        # Try chr mapping
        event_no_chr = {c.replace("chr", "") for c in event_chroms}
        genome_no_chr = {c.replace("chr", "") for c in genome_chroms}
        common = event_no_chr & genome_no_chr
        if common:
            issues.append(
                f"Chromosome naming mismatch (chr prefix). "
                f"Common chromosomes without prefix: {sorted(common)[:5]}. "
                f"Will auto-map."
            )
    else:
        logger.info("Event vs genome chromosome overlap: %d", len(event_vs_genome))

    gtf_vs_genome = gtf_chroms & genome_chroms
    if not gtf_vs_genome:
        issues.append("No overlap between GTF chromosomes and genome chromosomes!")
        gtf_no_chr = {c.replace("chr", "") for c in gtf_chroms}
        common = gtf_no_chr & genome_no_chr
        if common:
            issues.append(
                f"GTF/Genome chromosome naming mismatch. "
                f"Will auto-map."
            )

    if issues:
        for issue in issues:
            logger.warning("CHROMOSOME ISSUE: %s", issue)
    else:
        logger.info("Chromosome naming looks consistent across inputs.")

    return issues


def main():
    parser = argparse.ArgumentParser(description="Check input files for motif scanning pipeline")
    parser.add_argument("--event-table", required=True, type=Path)
    parser.add_argument("--gtf", required=True, type=Path)
    parser.add_argument("--genome-fasta", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    # Check each input
    event_df = check_event_table(args.event_table)
    gtf_df = check_gtf(args.gtf)
    genome_sizes = check_genome(args.genome_fasta)

    # Chromosome consistency
    issues = check_chromosome_consistency(event_df, gtf_df, genome_sizes)

    # Write summary
    summary = {
        "event_table": str(args.event_table),
        "event_table_rows": len(event_df),
        "event_table_columns": sorted(event_df.columns.tolist()),
        "supported_event_counts": {
            etype: int((event_df["event_type"] == etype).sum())
            for etype in SUPPORTED_EVENT_TYPES
        },
        "gtf_path": str(args.gtf),
        "gtf_exon_entries": len(gtf_df),
        "gtf_chromosomes": sorted(gtf_df["chrom"].unique().tolist())[:50],
        "genome_fasta": str(args.genome_fasta),
        "genome_chromosome_count": len(genome_sizes),
        "chromosome_naming_issues": issues,
    }
    summary_path = args.output_dir / "input_check_summary.json"
    with open(summary_path, "w") as fh:
        json.dump(summary, fh, indent=2, default=str)
    logger.info("Summary written to %s", summary_path)

    # Write event type table
    etype_path = args.output_dir / "event_type_distribution.tsv"
    event_df["event_type"].value_counts().reset_index().to_csv(
        etype_path, sep="\t", index=False, header=["event_type", "count"]
    )
    logger.info("Event type distribution written to %s", etype_path)

    if issues:
        logger.warning("Found %d chromosome consistency issues. Review before proceeding.", len(issues))
    else:
        logger.info("All input checks passed.")


if __name__ == "__main__":
    main()
