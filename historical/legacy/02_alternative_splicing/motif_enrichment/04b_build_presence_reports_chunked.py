#!/usr/bin/env python
"""Disk-based post-processing: presence matrix, denominator, eligibility, scan summary.

Uses DuckDB for presence matrix (avoids pandas OOM with 92M rows).
Reads existing fimo_hits_merged.tsv and sequence_metadata.tsv.
Does NOT regenerate merged hits or metadata join files.

Usage:
  python historical/legacy/02_alternative_splicing/motif_enrichment/04b_build_presence_reports_chunked.py \
    --merged-hits .../fimo_hits_merged.tsv \
    --metadata .../sequence_metadata.tsv \
    --motif-dir .../01_motifs/processed \
    --output-dir .../03_fimo/merged \
    --report-dir .../04_reports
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
logger = logging.getLogger("04b")

DATABASE_BATCH_MAP = {
    "rescue_ese": "RESCUE-ESE",
    "cisbp": "CISBP-RNA",
    "attract": "ATtRACT",
}


def build_presence_matrix(merged_path: Path, output_path: Path):
    """Use DuckDB to build sequence_motif_presence.tsv from merged hits.

    SQL: GROUP BY sequence_id, database_name, motif_id
    """
    logger.info("Building presence matrix (DuckDB)...")
    con = duckdb.connect()

    # Register the TSV file
    con.execute(f"""
        CREATE VIEW hits AS
        SELECT * FROM read_csv_auto('{merged_path}', sep='\\t', header=true,
            all_varchar=true)
    """)

    # Check column names
    cols = [r[0] for r in con.execute("DESCRIBE hits").fetchall()]
    logger.info("Columns in merged hits: %s", cols)

    # Build presence matrix
    sql = """
    SELECT
        sequence_id,
        database_name,
        motif_id,
        COUNT(*) AS hit_count,
        MAX(CAST(score AS DOUBLE)) AS best_score,
        MIN(TRY_CAST(p_value AS DOUBLE)) AS min_p_value,
        TRUE AS motif_present
    FROM hits
    GROUP BY sequence_id, database_name, motif_id
    """

    # Write directly to TSV
    con.execute(f"""
        COPY ({sql}) TO '{output_path}' (HEADER, DELIMITER '\\t')
    """)

    # Count rows
    n_rows = con.execute(f"SELECT COUNT(*) FROM ({sql})").fetchone()[0]
    con.close()
    logger.info("Presence matrix: %s (%d rows)", output_path, n_rows)
    return n_rows


def build_denominator_and_eligibility(
    metadata_path: Path,
    motif_dir: Path,
    output_dir: Path,
    output_elig_path: Path,
):
    """Build motif-level denominator and sequence-level eligibility from metadata + motif lists.

    RESCUE-ESE: exon-derived regions only.
    CISBP/ATtRACT: all regions.
    """
    logger.info("Building denominator and eligibility...")
    con = duckdb.connect()

    # Load metadata
    con.execute(f"""
        CREATE VIEW meta AS
        SELECT * FROM read_csv_auto('{metadata_path}', sep='\\t', header=true,
            all_varchar=true)
    """)
    n_meta = con.execute("SELECT COUNT(*) FROM meta").fetchone()[0]
    logger.info("Metadata: %d sequences", n_meta)

    # Load motif TSVs
    def load_motif_ids(tsv_name):
        tsv_path = motif_dir / tsv_name
        if not tsv_path.exists():
            return []
        df = pd.read_csv(tsv_path, sep="\t")
        if "motif_id" in df.columns:
            return df["motif_id"].tolist()
        return []

    rescue_ids = load_motif_ids("rescue_ese_hexamers.tsv")
    cisbp_ids = load_motif_ids("cisbp_splicing_rbp_motifs.tsv")
    attract_ids = load_motif_ids("attract_splicing_rbp_motifs.tsv")

    logger.info("Motif counts: RESCUE-ESE=%d, CISBP=%d, ATtRACT=%d",
                 len(rescue_ids), len(cisbp_ids), len(attract_ids))

    # Denominator: motif-level
    denom_rows = []

    # For each database, get eligible sequences by universe/event_type/region_type
    for db_name, motif_ids, exonic_only in [
        ("RESCUE-ESE", rescue_ids, True),
        ("CISBP-RNA", cisbp_ids, False),
        ("ATtRACT", attract_ids, False),
    ]:
        if exonic_only:
            eligible_sql = "SELECT * FROM meta WHERE region_class = 'exonic'"
        else:
            eligible_sql = "SELECT * FROM meta"

        eligible = con.execute(f"""
            SELECT source_universe, event_type, region_type, COUNT(DISTINCT sequence_id) AS n_eligible
            FROM ({eligible_sql})
            GROUP BY source_universe, event_type, region_type
        """).fetchall()

        for univ, etype, rtype, n_seq in eligible:
            for mid in motif_ids:
                denom_rows.append({
                    "database_name": db_name,
                    "database_module": DATABASE_BATCH_MAP.get(db_name.split("-")[0].lower(), db_name),
                    "motif_id": mid,
                    "source_universe": univ,
                    "event_type": etype,
                    "region_type": rtype,
                    "n_eligible_sequences": n_seq,
                })

    denom_df = pd.DataFrame(denom_rows)
    denom_path = output_dir / "sequence_motif_denominator.tsv"
    denom_df.to_csv(denom_path, sep="\t", index=False)
    logger.info("Denominator: %s (%d rows)", denom_path, len(denom_df))

    # Eligibility: per-sequence
    elig_rows = []
    for db_name, exonic_only in [
        ("RESCUE-ESE", True), ("CISBP-RNA", False), ("ATtRACT", False),
    ]:
        if exonic_only:
            cond = "region_class = 'exonic'"
        else:
            cond = "1=1"
        seqs = con.execute(f"""
            SELECT DISTINCT sequence_id FROM meta WHERE {cond}
            ORDER BY sequence_id
        """).fetchall()
        for (seq_id,) in seqs:
            elig_rows.append({"sequence_id": seq_id, "database_name": db_name, "eligible": True})

    elig_df = pd.DataFrame(elig_rows)
    elig_df.to_csv(output_elig_path, sep="\t", index=False)
    logger.info("Eligibility: %s (%d rows)", output_elig_path, len(elig_df))

    con.close()
    return len(denom_df), len(elig_df)


def build_scan_summary(
    merged_path: Path,
    metadata_path: Path,
    output_path: Path,
):
    """Build scan summary with DuckDB — aggregated hit counts joined with metadata stats."""
    logger.info("Building scan summary...")
    con = duckdb.connect()

    con.execute(f"""
        CREATE VIEW hits AS
        SELECT * FROM read_csv_auto('{merged_path}', sep='\\t', header=true, all_varchar=true)
    """)
    con.execute(f"""
        CREATE VIEW meta AS
        SELECT * FROM read_csv_auto('{metadata_path}', sep='\\t', header=true, all_varchar=true)
    """)

    # Aggregate hits — join with metadata to get event_type/region_type/universe
    hit_agg = con.execute("""
        SELECT
            h.database_name,
            m.source_universe,
            m.event_type,
            m.region_type,
            COUNT(*) AS hit_count,
            COUNT(DISTINCT h.sequence_id) AS n_hit_sequences
        FROM hits h
        LEFT JOIN meta m ON h.sequence_id = m.sequence_id
        GROUP BY h.database_name, m.source_universe, m.event_type, m.region_type
        ORDER BY h.database_name, m.source_universe, m.event_type, m.region_type
    """).fetchall()

    # Aggregate metadata
    meta_agg = con.execute("""
        SELECT
            source_universe,
            event_type,
            region_type,
            MAX(region_class) AS region_class,
            COUNT(DISTINCT sequence_id) AS sequence_count,
            AVG(TRY_CAST(actual_length AS DOUBLE)) AS mean_length,
            MEDIAN(TRY_CAST(actual_length AS DOUBLE)) AS median_length,
            AVG(TRY_CAST(gc_content AS DOUBLE)) AS mean_gc
        FROM meta
        GROUP BY source_universe, event_type, region_type
        ORDER BY source_universe, event_type, region_type
    """).fetchall()

    con.close()

    # Build summary rows
    meta_dict = {}
    for univ, etype, rtype, rclass, sc, ml, mdl, mgc in meta_agg:
        meta_dict[(univ, etype, rtype)] = (rclass or "", sc or 0, ml or 0, mdl or 0, mgc or 0)

    rows = []
    for db, univ, etype, rtype, hc, nhs in hit_agg:
        rclass, sc, ml, mdl, mgc = meta_dict.get(
            (univ, etype, rtype), ("", 0, 0, 0, 0))
        rows.append({
            "source_universe": univ,
            "event_type": etype,
            "region_type": rtype,
            "region_class": rclass,
            "sequence_count": sc,
            "mean_length": round(float(ml), 1) if ml else 0,
            "median_length": round(float(mdl), 1) if mdl else 0,
            "mean_gc": round(float(mgc), 4) if mgc else 0,
            "database_name": db,
            "fimo_hit_count": hc,
            "sequence_with_any_hit_count": nhs,
        })

    if rows:
        pd.DataFrame(rows).to_csv(output_path, sep="\t", index=False)
        logger.info("Scan summary: %s (%d rows)", output_path, len(rows))
    else:
        logger.warning("Scan summary empty — no hit aggregation rows")


def generate_readme(
    output_path: Path,
    rescue_count: int,
    cisbp_count: int,
    attract_count: int,
):
    """Generate README_motif_scanning.md."""
    content = f"""# Motif Scanning Report — Mus musculus / mm39 ONT DRS Project

## Overview
- **Organism:** Mus musculus
- **Reference genome:** mm39 / GRCm39
- **Analysis type:** Motif scanning only (NO enrichment analysis)
- **Run date:** {date.today().isoformat()}
- **FIMO/MEME Suite version:** 5.5.9

## Motif Databases

### 1. RESCUE-ESE ({rescue_count} hexamers)
- **Source:** Fairbrother et al. Science 2002; mouse-specific, Wayback Machine verified
- **Method:** Exact 6-mer matching (NOT FIMO)
- **Scope:** EXON-DERIVED REGIONS ONLY

### 2. CISBP-RNA ({cisbp_count} motifs)
- **Source:** CISBP-RNA Mus_musculus Species Archive (exact Motif_ID join)
- **Method:** FIMO --norc, p<1e-4
- **Scope:** All universes

### 3. ATtRACT ({attract_count} motifs)
- **Source:** ATtRACT.zip strict_core (ATtRACT_db.txt + pwm.txt)
- **Method:** FIMO --norc, p<1e-4
- **Scope:** All universes

## Output Files

- `03_fimo/merged/fimo_hits_merged.tsv` — All motif hits (CISBP + ATtRACT FIMO + RESCUE-ESE k-mer)
- `03_fimo/merged/fimo_hits_with_sequence_metadata.tsv` — Hits joined with sequence metadata
- `03_fimo/merged/sequence_motif_presence.tsv` — Motif-level presence matrix
- `03_fimo/merged/sequence_motif_denominator.tsv` — Motif-level denominator
- `03_fimo/merged/sequence_eligibility.tsv` — Per-sequence eligibility
- `04_reports/scan_summary.tsv` — Scan QC summary

## Important Notes
1. MOTIF SCANNING ONLY. Enrichment analysis NOT performed.
2. All sequences are transcript-oriented (RC for - strand).
3. CISBP-RNA: 247 valid motifs (18 empty-PWM motifs excluded, see cisbp_excluded_invalid_motifs.tsv).
4. ATtRACT: 827 strict_core motifs (expanded 992 available for sensitivity analysis).
5. RESCUE-ESE: 380 mouse-specific hexamers, exact k-mer matching.
"""
    with open(output_path, "w") as fh:
        fh.write(content)
    logger.info("README written: %s", output_path)


def main():
    parser = argparse.ArgumentParser(description="Disk-based post-processing (DuckDB)")
    parser.add_argument("--merged-hits", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--motif-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--report-dir", required=True, type=Path)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.report_dir.mkdir(parents=True, exist_ok=True)

    # 1. Presence matrix
    presence_path = args.output_dir / "sequence_motif_presence.tsv"
    n_presence = build_presence_matrix(args.merged_hits, presence_path)

    # 2. Denominator + eligibility
    denom_path = args.output_dir / "sequence_motif_denominator.tsv"
    elig_path = args.output_dir / "sequence_eligibility.tsv"
    n_denom, n_elig = build_denominator_and_eligibility(
        args.metadata, args.motif_dir, args.output_dir, elig_path)

    # 3. Scan summary
    summary_path = args.report_dir / "scan_summary.tsv"
    build_scan_summary(args.merged_hits, args.metadata, summary_path)

    # 4. README
    # Get motif counts from files
    rescue_df = pd.read_csv(args.motif_dir / "rescue_ese_hexamers.tsv", sep="\t")
    cisbp_df = pd.read_csv(args.motif_dir / "cisbp_splicing_rbp_motifs.tsv", sep="\t")
    attract_df = pd.read_csv(args.motif_dir / "attract_splicing_rbp_motifs.tsv", sep="\t")
    readme_path = args.report_dir / "README_motif_scanning.md"
    generate_readme(readme_path, len(rescue_df), len(cisbp_df), len(attract_df))

    # Summary
    logger.info("=" * 60)
    logger.info("POST-PROCESSING COMPLETE")
    logger.info("Presence matrix: %s (%d rows)", presence_path, n_presence)
    logger.info("Denominator: %s (%d rows)", denom_path, n_denom)
    logger.info("Eligibility: %s (%d rows)", elig_path, n_elig)
    logger.info("Scan summary: %s", summary_path)
    logger.info("README: %s", readme_path)


if __name__ == "__main__":
    main()
