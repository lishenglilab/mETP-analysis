#!/usr/bin/env python
"""Safe-aware merge: handles safe_sequence_id → original_sequence_id mapping
for CISBP/ATtRACT, while RESCUE-ESE uses original IDs directly.
Uses DuckDB for all heavy operations.
"""

from __future__ import annotations

import argparse
import os
import logging
import sys
from datetime import date
from pathlib import Path

import duckdb
import pandas as pd

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("04c")

DATABASE_BATCH_MAP = {
    "rescue_ese": "RESCUE-ESE",
    "cisbp": "CISBP-RNA",
    "attract": "ATtRACT",
}


def merge_and_normalize(args):
    """Step 1: Merge all raw hits, normalize sequence_ids."""
    con = duckdb.connect()
    raw_dir = Path(args.fimo_dir) / "raw_hits"
    merged_path = Path(args.output_dir) / "fimo_hits_merged.tsv"

    # Load safe-id map for CISBP/ATtRACT
    safe_map = pd.read_csv(args.safe_id_map, sep="\t",
                           usecols=["safe_sequence_id", "original_sequence_id"])
    safe_to_orig = dict(zip(safe_map["safe_sequence_id"], safe_map["original_sequence_id"]))
    logger.info("Safe-ID map: %d entries", len(safe_to_orig))

    # Process each batch
    all_parts = []
    for tsv_path in sorted(raw_dir.glob("*.tsv")):
        fname = tsv_path.stem
        parts = fname.split("__")
        if len(parts) < 2:
            continue
        db_prefix = parts[0]
        database_name = DATABASE_BATCH_MAP.get(db_prefix, db_prefix)
        batch_id = fname

        logger.info("Processing: %s -> %s", fname, database_name)

        # Detect format: pre-normalized (RESCUE-ESE) vs FIMO text (CISBP/ATtRACT)
        with open(tsv_path) as fh:
            first_line = fh.readline().strip()
        first_cols = [c.strip().lower().replace("-", "_").replace(" ", "_")
                      for c in first_line.split("\t")]
        is_pre_normalized = "database_name" in first_cols

        if is_pre_normalized:
            # RESCUE-ESE: direct read, sequence_id is original
            logger.info("  Pre-normalized format (RESCUE-ESE)")
            df = pd.read_csv(tsv_path, sep="\t")
            df["original_fimo_sequence_id"] = df["sequence_id"]
            # sequence_id stays as-is (original)
            all_parts.append(df)
        else:
            # FIMO text: need to map safe_sequence_id → original_sequence_id
            logger.info("  FIMO text format (CISBP/ATtRACT)")
            df = pd.read_csv(tsv_path, sep="\t")
            # Map: sequence_name (safe) → sequence_id (original)
            df["original_fimo_sequence_id"] = df["sequence_name"]
            df["sequence_id"] = df["sequence_name"].map(safe_to_orig)
            unmapped = df["sequence_id"].isna().sum()
            if unmapped > 0:
                logger.warning("  %d rows could not be mapped!", unmapped)
            # Add standard columns
            df["database_name"] = database_name
            df["database_module"] = "fimo" if database_name != "RESCUE-ESE" else "exact_kmer"
            df["batch_id"] = batch_id
            all_parts.append(df)

    merged = pd.concat(all_parts, ignore_index=True)
    merged.to_csv(merged_path, sep="\t", index=False)
    n = len(merged)
    logger.info("Merged hits: %s (%d rows)", merged_path, n)

    # Quick stats
    for db in sorted(merged["database_name"].unique()):
        sub = merged[merged["database_name"] == db]
        logger.info("  %s: %d hits, %d unique seqs",
                     db, len(sub), sub["sequence_id"].nunique())

    con.close()
    return n


def join_metadata(args):
    """Step 2: Join merged hits with sequence metadata."""
    con = duckdb.connect()

    merged_path = Path(args.output_dir) / "fimo_hits_merged.tsv"
    joined_path = Path(args.output_dir) / "fimo_hits_with_sequence_metadata.tsv"

    con.execute(f"""
        CREATE VIEW hits AS
        SELECT * FROM read_csv_auto('{merged_path}', sep='\\t', header=true, all_varchar=true)
    """)
    con.execute(f"""
        CREATE VIEW meta AS
        SELECT * FROM read_csv_auto('{args.metadata}', sep='\\t', header=true, all_varchar=true)
    """)

    n_hits = con.execute("SELECT COUNT(*) FROM hits").fetchone()[0]
    logger.info("Hits: %d", n_hits)

    # Join and write
    con.execute(f"""
        COPY (
            SELECT h.*, m.source_universe, m.event_type, m.region_type,
                   m.region_class, m.gene_id, m.chrom, m.strand AS meta_strand,
                   m.start_0based, m.end_0based, m.start_1based, m.end_1based,
                   m.actual_length, m.gc_content
            FROM hits h
            LEFT JOIN meta m ON h.sequence_id = m.sequence_id
        ) TO '{joined_path}' (HEADER, DELIMITER '\\t')
    """)

    # Check missing rates
    total = con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{joined_path}', sep='\\t', header=true, all_varchar=true)").fetchone()[0]
    logger.info("Joined: %s (%d rows)", joined_path, total)

    missing_ok = True
    for col in ["source_universe", "event_type", "region_type", "region_class"]:
        missing = con.execute(f"""
            SELECT COUNT(*) FROM read_csv_auto('{joined_path}', sep='\\t', header=true, all_varchar=true)
            WHERE {col} IS NULL OR {col} = ''
        """).fetchone()[0]
        rate = missing / total if total > 0 else 0
        status = "✅" if rate <= 0.01 else "❌"
        logger.info("  %s: %d missing (%.4f%%) %s", col, missing, 100*rate, status)
        if rate > 0.01:
            missing_ok = False

    con.close()

    if not missing_ok:
        logger.error("FATAL: metadata join missing rate > 1% — stopping")
        sys.exit(1)

    return missing_ok


def build_presence_matrix(args):
    """Step 3: Build sequence_motif_presence.tsv (DuckDB)."""
    merged_path = Path(args.output_dir) / "fimo_hits_merged.tsv"
    presence_path = Path(args.output_dir) / "sequence_motif_presence.tsv"

    con = duckdb.connect()
    con.execute(f"""
        COPY (
            SELECT
                sequence_id,
                database_name,
                motif_id,
                COUNT(*) AS hit_count,
                MAX(TRY_CAST(score AS DOUBLE)) AS best_score,
                MIN(TRY_CAST(p_value AS DOUBLE)) AS min_p_value,
                TRUE AS motif_present
            FROM read_csv_auto('{merged_path}', sep='\\t', header=true, all_varchar=true)
            GROUP BY sequence_id, database_name, motif_id
        ) TO '{presence_path}' (HEADER, DELIMITER '\\t')
    """)
    n = con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{presence_path}', sep='\\t', header=true)").fetchone()[0]
    logger.info("Presence matrix: %s (%d rows)", presence_path, n)
    con.close()
    return n


def build_denominator_eligibility(args):
    """Step 4: Build denominator and eligibility from metadata + motif lists."""
    meta_path = Path(args.metadata)
    motif_dir = Path(args.fimo_dir).parent / "01_motifs" / "processed"
    denom_path = Path(args.output_dir) / "sequence_motif_denominator.tsv"
    elig_path = Path(args.output_dir) / "sequence_eligibility.tsv"

    con = duckdb.connect()
    con.execute(f"""
        CREATE VIEW meta AS
        SELECT * FROM read_csv_auto('{meta_path}', sep='\\t', header=true, all_varchar=true)
    """)

    # Load motif IDs
    def load_ids(fname):
        p = motif_dir / fname
        if p.exists():
            df = pd.read_csv(p, sep="\t")
            return df["motif_id"].tolist() if "motif_id" in df.columns else []
        return []

    rescue_ids = load_ids("rescue_ese_hexamers.tsv")
    cisbp_ids = load_ids("cisbp_splicing_rbp_motifs.tsv")
    attract_ids = load_ids("attract_splicing_rbp_motifs.tsv")
    logger.info("Motif counts: RESCUE=%d, CISBP=%d, ATtRACT=%d",
                 len(rescue_ids), len(cisbp_ids), len(attract_ids))

    denom_rows = []
    for db_name, motif_ids, exonic_only in [
        ("RESCUE-ESE", rescue_ids, True),
        ("CISBP-RNA", cisbp_ids, False),
        ("ATtRACT", attract_ids, False),
    ]:
        cond = "region_class = 'exonic'" if exonic_only else "1=1"
        rows = con.execute(f"""
            SELECT source_universe, event_type, region_type, COUNT(DISTINCT sequence_id)
            FROM meta WHERE {cond}
            GROUP BY source_universe, event_type, region_type
        """).fetchall()
        for univ, etype, rtype, n_seq in rows:
            for mid in motif_ids:
                denom_rows.append({
                    "database_name": db_name, "motif_id": mid,
                    "source_universe": univ, "event_type": etype,
                    "region_type": rtype, "n_eligible_sequences": n_seq,
                })

    pd.DataFrame(denom_rows).to_csv(denom_path, sep="\t", index=False)
    logger.info("Denominator: %s (%d rows)", denom_path, len(denom_rows))

    # Eligibility
    elig_rows = []
    for db_name, exonic_only in [("RESCUE-ESE", True), ("CISBP-RNA", False), ("ATtRACT", False)]:
        cond = "region_class = 'exonic'" if exonic_only else "1=1"
        seqs = con.execute(f"SELECT DISTINCT sequence_id FROM meta WHERE {cond}").fetchall()
        for (s,) in seqs:
            elig_rows.append({"sequence_id": s, "database_name": db_name, "eligible": True})

    pd.DataFrame(elig_rows).to_csv(elig_path, sep="\t", index=False)
    logger.info("Eligibility: %s (%d rows)", elig_path, len(elig_rows))
    con.close()


def build_scan_summary(args):
    """Step 5: Build scan summary."""
    merged_path = Path(args.output_dir) / "fimo_hits_merged.tsv"
    joined_path = Path(args.output_dir) / "fimo_hits_with_sequence_metadata.tsv"
    summary_path = Path(args.report_dir) / "scan_summary.tsv"

    con = duckdb.connect()
    con.execute(f"""
        CREATE VIEW j AS
        SELECT * FROM read_csv_auto('{joined_path}', sep='\\t', header=true, all_varchar=true)
    """)

    rows = con.execute("""
        SELECT
            database_name, source_universe, event_type, region_type,
            MAX(region_class) AS region_class,
            COUNT(*) AS hit_count,
            COUNT(DISTINCT sequence_id) AS n_hit_sequences,
            AVG(TRY_CAST(actual_length AS DOUBLE)) AS mean_length,
            MEDIAN(TRY_CAST(actual_length AS DOUBLE)) AS median_length,
            COUNT(DISTINCT sequence_id) AS sequence_count
        FROM j
        WHERE source_universe IS NOT NULL AND source_universe != ''
        GROUP BY database_name, source_universe, event_type, region_type
        ORDER BY database_name, source_universe, event_type, region_type
    """).fetchall()

    if rows:
        cols = ["database_name", "source_universe", "event_type", "region_type",
                "region_class", "hit_count", "n_hit_sequences", "mean_length",
                "median_length", "sequence_count"]
        pd.DataFrame(rows, columns=cols).to_csv(summary_path, sep="\t", index=False)
        logger.info("Scan summary: %s (%d rows)", summary_path, len(rows))
    con.close()


def generate_readme(args, rescue_n, cisbp_n, attract_n):
    """Step 6: README."""
    content = f"""# Motif Scanning Report — Mus musculus / mm39 ONT DRS Project

## Overview
- **Organism:** Mus musculus / mm39
- **Analysis type:** Motif scanning only (NO enrichment)
- **Run date:** {date.today().isoformat()}
- **FIMO/MEME Suite:** 5.5.9

## Databases
- **RESCUE-ESE:** {rescue_n} mouse-specific hexamers (exact k-mer)
- **CISBP-RNA:** {cisbp_n} Mus_musculus Species Archive motifs (FIMO --norc, p<1e-4)
- **ATtRACT:** {attract_n} strict_core motifs (FIMO --norc, p<1e-4)

## Key notes
- FIMO-safe FASTA headers used (colon/pipes replaced with underscores)
- RESCUE-ESE uses exact k-mer matching on exon-derived regions only
- CISBP-RNA: 18 empty-PWM motifs excluded (see cisbp_excluded_invalid_motifs.tsv)
- ATtRACT: strict_core version (827 motifs), expanded (992) available for sensitivity
"""
    with open(Path(args.report_dir) / "README_motif_scanning.md", "w") as fh:
        fh.write(content)
    logger.info("README written")


def main():
    parser = argparse.ArgumentParser(description="Safe-aware merge and report")
    parser.add_argument("--fimo-dir", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--safe-id-map", required=True, type=Path)
    parser.add_argument("--motif-manifest", type=Path, default=None)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--report-dir", required=True, type=Path)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.report_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: Merge + normalize
    logger.info("=" * 60)
    logger.info("Step 1: Merge and normalize sequence_ids")
    merge_and_normalize(args)

    # Step 2: Join with metadata
    logger.info("=" * 60)
    logger.info("Step 2: Join with metadata")
    join_metadata(args)

    # Step 3: Presence matrix
    logger.info("=" * 60)
    logger.info("Step 3: Build presence matrix")
    build_presence_matrix(args)

    # Step 4: Denominator + eligibility
    logger.info("=" * 60)
    logger.info("Step 4: Build denominator and eligibility")
    build_denominator_eligibility(args)

    # Step 5: Scan summary
    logger.info("=" * 60)
    logger.info("Step 5: Build scan summary")
    build_scan_summary(args)

    # Step 6: README
    motif_dir = Path(args.fimo_dir).parent / "01_motifs" / "processed"
    rescue_n = len(pd.read_csv(motif_dir / "rescue_ese_hexamers.tsv", sep="\t"))
    cisbp_n = len(pd.read_csv(motif_dir / "cisbp_splicing_rbp_motifs.tsv", sep="\t"))
    attract_n = len(pd.read_csv(motif_dir / "attract_splicing_rbp_motifs.tsv", sep="\t"))
    generate_readme(args, rescue_n, cisbp_n, attract_n)

    logger.info("=" * 60)
    logger.info("SAFE-AWARE MERGE COMPLETE")


if __name__ == "__main__":
    main()
