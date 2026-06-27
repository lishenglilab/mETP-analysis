#!/usr/bin/env python3
"""Prepare sample metadata and GENCODE reference splice junctions.

Purpose:
  Convert project sample metadata and GENCODE vM29 exon annotations into
  reusable metadata and reference-junction tables for downstream
  AlphaGenome support analysis.

Required inputs:
  --root containing groupInfo.RDS, flair.quantify.tpm.tsv,
  project_events.psi, and gencode.vM29.primary_assembly.annotation.gtf.

Main outputs:
  sample_metadata.tsv, sample_metadata_qc.json,
  gencode_vM29_annotated_junctions.tsv,
  gencode_vM29_annotated_junctions.unique.tsv, and
  reference_junction_summary.json in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only prepares local
  reference and metadata inputs.

Coordinate note:
  GTF uses 1-based closed intervals. The script converts to 0-based
  half-open intervals by subtracting 1 from start and keeping end unchanged:
    exon_start_0based = GTF_start - 1
    exon_end_0based   = GTF_end
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Any, Optional

import numpy as np
import pandas as pd

PRIMARY_CHROMS = {f"chr{i}" for i in range(1, 20)} | {"chrX", "chrY"}
EXCLUDED_CHROM_PATTERNS = re.compile(r"chrM|_random|_alt|_fix|_unplaced|Un_|GL[0-9]|JH[0-9]|KB[0-9]")

ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')


def parse_gtf_attributes(attr_str: str) -> dict[str, str]:
    """Parse GTF attribute string into a dict."""
    result = {}
    for key, val in ATTR_RE.findall(attr_str):
        result[key] = val
    return result


def chrom_allowed(chrom: str) -> bool:
    if chrom in PRIMARY_CHROMS:
        return True
    return False


def format_intron_coordinates(
    chrom: str,
    strand: str,
    exon_start_0based: int,
    exon_end_0based: int,
    next_exon_start_0based: int,
    next_exon_end_0based: int,
) -> dict[str, Any]:
    intron_start_0based = exon_end_0based
    intron_end_0based = next_exon_start_0based
    intron_length = intron_end_0based - intron_start_0based

    if strand == "+":
        donor_boundary_0based = intron_start_0based
        acceptor_boundary_0based = intron_end_0based
    else:
        donor_boundary_0based = intron_end_0based
        acceptor_boundary_0based = intron_start_0based

    return {
        "chrom": chrom,
        "strand": strand,
        "intron_start_0based": intron_start_0based,
        "intron_end_0based": intron_end_0based,
        "intron_length": intron_length,
        "donor_boundary_0based": donor_boundary_0based,
        "acceptor_boundary_0based": acceptor_boundary_0based,
    }


def build_annotated_junctions(gtf_path: Path) -> pd.DataFrame:
    """Parse GENCODE GTF and build exonic intron junctions per transcript."""
    rows = []
    seen_transcripts = set()

    for chunk in pd.read_csv(
        gtf_path, sep="\t", comment="#", header=None,
        names=["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"],
        dtype=str, chunksize=500000,
    ):
        exons = chunk[chunk["feature"] == "exon"].copy()
        exons["start"] = pd.to_numeric(exons["start"], errors="coerce")
        exons["end"] = pd.to_numeric(exons["end"], errors="coerce")

        for _, row_data in exons.iterrows():
            chrom = str(row_data["seqname"])
            if not chrom_allowed(chrom):
                continue

            attrs = parse_gtf_attributes(str(row_data["attributes"]))
            gene_id = attrs.get("gene_id", "")
            transcript_id = attrs.get("transcript_id", "")
            if not transcript_id:
                continue

            seen_transcripts.add(transcript_id)

            exon_start_0based = int(row_data["start"]) - 1  # GTF 1-based → 0-based
            exon_end_0based = int(row_data["end"])          # GTF end unchanged

            rows.append({
                "chrom": chrom,
                "strand": str(row_data["strand"]),
                "transcript_id": transcript_id,
                "gene_id": gene_id,
                "gene_type": attrs.get("gene_type", ""),
                "gene_name": attrs.get("gene_name", ""),
                "transcript_type": attrs.get("transcript_type", ""),
                "transcript_name": attrs.get("transcript_name", ""),
                "tags": attrs.get("tag", ""),
                "exon_start_0based": exon_start_0based,
                "exon_end_0based": exon_end_0based,
            })

    exons_df = pd.DataFrame(rows)
    if exons_df.empty:
        return pd.DataFrame()

    # Sort exons per transcript by genomic coordinate
    exons_df = exons_df.sort_values(["transcript_id", "exon_start_0based"])

    # Build junctions between adjacent exons of the same transcript
    junction_rows = []
    for transcript_id, group in exons_df.groupby("transcript_id", sort=False):
        group = group.reset_index(drop=True)
        if len(group) < 2:
            continue
        for i in range(len(group) - 1):
            e1 = group.iloc[i]
            e2 = group.iloc[i + 1]
            j = format_intron_coordinates(
                e1["chrom"], e1["strand"],
                e1["exon_start_0based"], e1["exon_end_0based"],
                e2["exon_start_0based"], e2["exon_end_0based"],
            )
            j.update({
                "transcript_id": transcript_id,
                "gene_id": e1["gene_id"],
                "gene_name": e1["gene_name"],
                "gene_type": e1["gene_type"],
                "transcript_type": e1["transcript_type"],
                "transcript_name": e1["transcript_name"],
                "tags": e1["tags"],
            })
            junction_rows.append(j)

    junctions_df = pd.DataFrame(junction_rows)
    if junctions_df.empty:
        return junctions_df

    junctions_df["is_protein_coding_transcript"] = junctions_df["transcript_type"].str.contains("protein_coding", na=False)
    junctions_df["is_basic_tag"] = junctions_df["tags"].str.contains("basic", na=False)

    junctions_df["annotated_junction_id"] = (
        junctions_df["chrom"] + ":"
        + junctions_df["intron_start_0based"].astype(str) + "-"
        + junctions_df["intron_end_0based"].astype(str) + ":"
        + junctions_df["strand"]
    )

    cols = [
        "annotated_junction_id", "chrom", "strand",
        "intron_start_0based", "intron_end_0based", "intron_length",
        "donor_boundary_0based", "acceptor_boundary_0based",
        "gene_id", "gene_name", "gene_type",
        "transcript_id", "transcript_type", "transcript_name", "tags",
        "is_protein_coding_transcript", "is_basic_tag",
    ]
    return junctions_df[cols].reset_index(drop=True)


def build_unique_junctions(junctions_df: pd.DataFrame) -> pd.DataFrame:
    """Deduplicate junctions by chrom, strand, intron_start_0based, intron_end_0based."""
    group_cols = ["chrom", "strand", "intron_start_0based", "intron_end_0based", "intron_length"]
    agg = junctions_df.groupby(group_cols, dropna=False).agg(
        n_annotated_transcripts=("transcript_id", "nunique"),
        annotated_gene_ids=("gene_id", lambda x: ";".join(sorted(set(x.astype(str))))),
        annotated_gene_names=("gene_name", lambda x: ";".join(sorted(set(x[x != ""].astype(str)))) if (x != "").any() else ""),
        annotated_transcript_types=("transcript_type", lambda x: ";".join(sorted(set(x.astype(str))))),
        any_protein_coding_transcript=("is_protein_coding_transcript", "any"),
        any_basic_tag=("is_basic_tag", "any"),
        donor_boundary_0based=("donor_boundary_0based", "first"),
        acceptor_boundary_0based=("acceptor_boundary_0based", "first"),
    ).reset_index()
    agg["annotated_junction_id"] = (
        agg["chrom"] + ":"
        + agg["intron_start_0based"].astype(str) + "-"
        + agg["intron_end_0based"].astype(str) + ":"
        + agg["strand"]
    )
    return agg


def process_sample_metadata(
    rds_path: Path,
    tpm_path: Path,
    psi_path: Path,
    outdir: Path,
) -> dict[str, Any]:
    """Read groupInfo.RDS and produce sample_metadata.tsv with QC."""
    import pyreadr

    result = pyreadr.read_r(str(rds_path))
    meta = result[list(result.keys())[0]]
    # Standardize column names
    meta.columns = [str(c).strip() for c in meta.columns]

    expected_cols = {"Sample_id", "Organ_name", "Gender", "group"}
    missing = expected_cols - set(meta.columns)
    if missing:
        raise ValueError(f"groupInfo.RDS missing expected columns: {missing}")

    # Check uniqueness
    n_unique = int(meta["Sample_id"].nunique())
    n_total = int(len(meta))
    sample_id_unique = n_unique == n_total

    # Read sample names from TPM and PSI
    tpm_samples = list(pd.read_csv(tpm_path, sep="\t", nrows=0).columns)
    # Remove the first column (transcript_id)
    tpm_samples = tpm_samples[1:] if tpm_samples else []

    psi_samples = list(pd.read_csv(psi_path, sep="\t", nrows=0).columns)
    psi_samples = psi_samples[1:] if psi_samples else []  # Remove event_id col

    meta_samples = set(meta["Sample_id"].astype(str))
    tpm_set = set(tpm_samples)
    psi_set = set(psi_samples)

    n_in_tpm = int(len(meta_samples & tpm_set))
    n_in_psi = int(len(meta_samples & psi_set))
    common_all = int(len(meta_samples & tpm_set & psi_set))

    # Recompute group
    meta["group_recomputed"] = meta["Organ_name"].astype(str) + "_" + meta["Gender"].astype(str)

    group_mismatch_mask = (
        meta["group"].notna()
        & (meta["group"] != "")
        & (meta["group"].astype(str) != meta["group_recomputed"].astype(str))
    )
    n_group_mismatch = int(group_mismatch_mask.sum())
    if n_group_mismatch:
        warnings.warn(f"group mismatch with recomputed group for {n_group_mismatch} samples; group_recomputed column added")

    meta_out = meta[["Sample_id", "Organ_name", "Gender", "group", "group_recomputed"]].copy()
    if "Data_id" in meta.columns:
        meta_out["Data_id"] = meta["Data_id"]
    meta_out.to_csv(outdir / "sample_metadata.tsv", sep="\t", index=False)

    qc = {
        "n_samples_metadata": int(len(meta)),
        "n_samples_in_tpm": int(len(tpm_set)),
        "n_samples_in_psi": int(len(psi_set)),
        "n_common_metadata_tpm_psi": common_all,
        "metadata_only_samples": sorted(meta_samples - tpm_set - psi_set),
        "tpm_only_samples": sorted(tpm_set - meta_samples),
        "psi_only_samples": sorted(psi_set - meta_samples),
        "organ_name_counts": meta["Organ_name"].value_counts().to_dict(),
        "gender_counts": meta["Gender"].value_counts().to_dict(),
        "group_counts": meta["group"].value_counts().to_dict(),
        "sample_id_unique": sample_id_unique,
        "n_group_mismatch": n_group_mismatch,
    }
    with open(outdir / "sample_metadata_qc.json", "w", encoding="utf-8") as fh:
        json.dump(qc, fh, indent=2, ensure_ascii=False, default=str)

    return qc


def log_time(msg: str) -> None:
    import datetime
    print(f"[{datetime.datetime.now().isoformat()}] {msg}", flush=True)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Batch 1: Prepare metadata and reference junctions")
    parser.add_argument("--root", required=True, type=Path, help="Root data directory")
    parser.add_argument("--outdir", required=True, type=Path, help="Output directory")
    args = parser.parse_args(argv)

    root = args.root
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    # ── Task A: Sample metadata ──
    log_time("Task A: Processing sample metadata from groupInfo.RDS")
    rds_path = root / "groupInfo.RDS"
    if not rds_path.exists():
        print(f"ERROR: groupInfo.RDS not found at {rds_path}", file=sys.stderr)
        return 1

    tpm_path = root / "flair.quantify.tpm.tsv"
    psi_path = root / "project_events.psi"

    qc = process_sample_metadata(rds_path, tpm_path, psi_path, outdir)
    log_time(f"Task A done: {qc['n_samples_metadata']} metadata samples, {qc['n_common_metadata_tpm_psi']} common with TPM+PSI")

    # ── Task B: GENCODE annotated junctions ──
    log_time("Task B: Building GENCODE vM29 annotated junction table")
    gtf_path = root / "gencode.vM29.primary_assembly.annotation.gtf"
    if not gtf_path.exists():
        print(f"ERROR: GENCODE GTF not found at {gtf_path}", file=sys.stderr)
        return 1

    junctions = build_annotated_junctions(gtf_path)
    log_time(f"Parsed {len(junctions)} total intron junctions from GENCODE")

    junctions.to_csv(outdir / "gencode_vM29_annotated_junctions.tsv", sep="\t", index=False)

    junctions_unique = build_unique_junctions(junctions)
    log_time(f"Deduplicated to {len(junctions_unique)} unique junctions")

    junctions_unique.to_csv(outdir / "gencode_vM29_annotated_junctions.unique.tsv", sep="\t", index=False)

    n_protein_coding = int(junctions_unique["any_protein_coding_transcript"].sum())
    n_basic = int(junctions_unique["any_basic_tag"].sum())

    ref_summary = {
        "coordinate_system": "0based_half_open",
        "gtf_coordinate_conversion": "exon_start_0based = GTF_start - 1; exon_end_0based = GTF_end",
        "primary_chromosomes": sorted(PRIMARY_CHROMS),
        "n_total_exon_rows_parsed": len(junctions),
        "n_unique_junctions": len(junctions_unique),
        "n_junctions_with_protein_coding_transcript": n_protein_coding,
        "n_junctions_with_basic_tag": n_basic,
        "n_transcripts_with_junctions": int(junctions["transcript_id"].nunique()),
        "n_genes_with_junctions": int(junctions["gene_id"].nunique()),
        "median_intron_length": float(junctions_unique["intron_length"].median()),
        "intron_length_q1": float(junctions_unique["intron_length"].quantile(0.25)),
        "intron_length_q3": float(junctions_unique["intron_length"].quantile(0.75)),
        "min_intron_length": int(junctions_unique["intron_length"].min()),
        "max_intron_length": int(junctions_unique["intron_length"].max()),
    }
    with open(outdir / "reference_junction_summary.json", "w", encoding="utf-8") as fh:
        json.dump(ref_summary, fh, indent=2, ensure_ascii=False, default=str)
    log_time(f"Task B done: {ref_summary['n_unique_junctions']} unique junctions")

    log_time("Batch 1 script 00 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
