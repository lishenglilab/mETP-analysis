#!/usr/bin/env python3
"""Build event expression tables from TPM, PSI, and SUPPA IOE inputs.

Purpose:
  Summarize DRS alternative-splicing event expression using transcript TPM,
  SUPPA2 PSI, IOE transcript membership, sample metadata, and the candidate
  event set used for AlphaGenome analysis.

Required inputs:
  --root containing flair.quantify.tpm.tsv, project_events.psi,
  mergeEvents.ioe, and candidate_events_for_alphagenome_whole_gene.tsv;
  --sample-metadata from script 00.

Main outputs:
  event_sample_expression.long.tsv, event_expression_summary.tsv,
  event_group_expression_summary.tsv, event_organ_expression_summary.tsv,
  event_organ_level_summary.tsv, and event_expression_summary.json in
  --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only processes local DRS
  expression and event annotation tables.

Definitions:
  event_total_TPM(sample) = sum TPM of total_transcripts in sample
  PSI(sample) = SUPPA2 PSI
  event_alt_TPM(sample) = event_total_TPM(sample) * PSI(sample)
  event_non_alt_TPM(sample) = event_total_TPM(sample) * (1 - PSI(sample))
  expression_qualified = event_total_TPM >= 1 AND PSI not NA

event_alt_TPM is interpreted as SUPPA2 alternative/numerator transcript expression,
NOT simply "TPM of the alternatively spliced transcript."
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Optional

import numpy as np
import pandas as pd


def log_time(msg: str) -> None:
    import datetime
    print(f"[{datetime.datetime.now().isoformat()}] {msg}", flush=True)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Batch 2: Build event expression tables")
    parser.add_argument("--root", required=True, type=Path, help="Root data directory")
    parser.add_argument("--sample-metadata", required=True, type=Path, help="sample_metadata.tsv path")
    parser.add_argument("--outdir", required=True, type=Path, help="Output directory")
    args = parser.parse_args(argv)

    root = args.root
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    # ── Load inputs ──
    log_time("Loading TPM matrix...")
    tpm = pd.read_csv(root / "flair.quantify.tpm.tsv", sep="\t", index_col=0)
    tpm.index = tpm.index.astype(str)
    tpm.columns = [str(c).strip() for c in tpm.columns]
    # Convert data columns
    for c in tpm.columns:
        tpm[c] = pd.to_numeric(tpm[c], errors="coerce")
    log_time(f"TPM: {tpm.shape[0]} transcripts x {tpm.shape[1]} samples")

    log_time("Loading PSI matrix...")
    psi = pd.read_csv(root / "project_events.psi", sep="\t", index_col=0)
    psi.index = psi.index.astype(str)
    psi.columns = [str(c).strip() for c in psi.columns]
    for c in psi.columns:
        psi[c] = pd.to_numeric(psi[c], errors="coerce")
    log_time(f"PSI: {psi.shape[0]} events x {psi.shape[1]} samples")

    log_time("Loading IOE...")
    ioe = pd.read_csv(root / "mergeEvents.ioe", sep="\t", dtype=str, skiprows=6)
    ioe.columns = ["seqname", "gene_id", "event_id", "alternative_transcripts", "total_transcripts"]
    log_time(f"IOE: {len(ioe)} events")

    log_time("Loading sample metadata...")
    sample_meta = pd.read_csv(args.sample_metadata, sep="\t", dtype=str)

    log_time("Loading candidate events...")
    candidates = pd.read_csv(root / "candidate_events_for_alphagenome_whole_gene.tsv", sep="\t", dtype=str)
    candidate_event_set = set(candidates["event_id"].astype(str))

    # ── Common samples ──
    tpm_samples = list(tpm.columns)
    psi_samples = list(psi.columns)
    metadata_samples = set(sample_meta["Sample_id"].astype(str))
    samples_common = sorted(set(tpm_samples) & set(psi_samples) & metadata_samples)
    log_time(f"Common samples (TPM & PSI & metadata): {len(samples_common)}")

    # Restrict to common samples
    tpm = tpm[samples_common]
    psi = psi[samples_common]

    # ── Compute event_total_TPM ──
    log_time("Exploding IOE total_transcripts -> event-transcript pairs...")
    ioe_exploded = ioe[["event_id", "gene_id", "total_transcripts"]].copy()
    ioe_exploded["total_transcripts"] = ioe_exploded["total_transcripts"].str.split(",")
    ioe_exploded = ioe_exploded.explode("total_transcripts")
    ioe_exploded["total_transcripts"] = ioe_exploded["total_transcripts"].str.strip()
    ioe_exploded = ioe_exploded.rename(columns={"total_transcripts": "transcript_id"})
    log_time(f"Exploded: {len(ioe_exploded)} event-transcript pairs")

    # Filter to transcripts in TPM index
    tpm_index_set = set(tpm.index)
    ioe_exploded = ioe_exploded[ioe_exploded["transcript_id"].isin(tpm_index_set)]
    log_time(f"After TPM filter: {len(ioe_exploded)} pairs")

    # Merge TPM values and sum per event
    log_time("Merging TPM values and summing per event...")
    tpm_stacked = tpm.stack().reset_index()
    tpm_stacked.columns = ["transcript_id", "sample", "TPM"]
    tpm_stacked["TPM"] = pd.to_numeric(tpm_stacked["TPM"], errors="coerce").fillna(0.0)

    merged = ioe_exploded.merge(tpm_stacked, on="transcript_id", how="inner")
    event_tpm = merged.groupby(["event_id", "sample"])["TPM"].sum().reset_index()
    event_tpm = event_tpm.pivot(index="event_id", columns="sample", values="TPM")
    log_time(f"event_tpm matrix: {event_tpm.shape[0]} events x {event_tpm.shape[1]} samples")

    # ── Build long table ──
    log_time("Building long-format event_sample_expression table...")

    # Stack event_tpm and psi to long format, then merge
    event_tpm_long = event_tpm.stack().reset_index()
    event_tpm_long.columns = ["event_id", "sample", "event_total_TPM"]

    psi_long = psi.stack().reset_index()
    psi_long.columns = ["event_id", "sample", "PSI"]

    long_df = event_tpm_long.merge(psi_long, on=["event_id", "sample"], how="outer")

    # Fill: events without TPM get NaN total_TPM, events without PSI get NaN PSI
    # Parse gene_id and event_type from event_id
    parts = long_df["event_id"].str.split(";", n=1)
    long_df["gene_id"] = parts.str[0]
    long_df["event_type"] = parts.str[1].str.split(":").str[0].str.split("_").str[0].fillna("")

    # Add metadata
    meta_lookup = sample_meta.set_index("Sample_id")
    long_df["Organ_name"] = long_df["sample"].map(lambda s: str(meta_lookup.loc[s, "Organ_name"]) if s in meta_lookup.index else "")
    long_df["Gender"] = long_df["sample"].map(lambda s: str(meta_lookup.loc[s, "Gender"]) if s in meta_lookup.index else "")
    long_df["group"] = long_df["sample"].map(lambda s: str(meta_lookup.loc[s, "group"]) if s in meta_lookup.index else "")

    # Derived columns
    long_df["event_total_TPM_ge1"] = long_df["event_total_TPM"] >= 1.0
    long_df["PSI_not_NA"] = long_df["PSI"].notna()
    long_df["expression_qualified"] = long_df["event_total_TPM_ge1"] & long_df["PSI_not_NA"]

    # event_alt_TPM and event_non_alt_TPM
    psi_vals = long_df["PSI"].fillna(np.nan)
    tpm_vals = long_df["event_total_TPM"].fillna(np.nan)
    long_df["event_alt_TPM"] = np.where(long_df["PSI_not_NA"], tpm_vals * psi_vals, np.nan)
    long_df["event_non_alt_TPM"] = np.where(long_df["PSI_not_NA"], tpm_vals * (1 - psi_vals), np.nan)
    long_df["event_alt_TPM_ge1"] = long_df["event_alt_TPM"] >= 1.0

    long_df["pass_candidate_whole_gene_event"] = long_df["event_id"].isin(candidate_event_set)

    # Select and order columns
    long_out_cols = [
        "event_id", "gene_id", "event_type", "sample", "Organ_name", "Gender", "group",
        "event_total_TPM", "PSI", "event_alt_TPM", "event_non_alt_TPM",
        "event_total_TPM_ge1", "event_alt_TPM_ge1", "PSI_not_NA", "expression_qualified",
        "pass_candidate_whole_gene_event",
    ]
    long_df = long_df[long_out_cols]
    log_time(f"Long table: {len(long_df)} rows")
    long_df.to_csv(outdir / "event_sample_expression.long.tsv", sep="\t", index=False)

    # ── Event summary ──
    log_time("Building event expression summary...")
    g = long_df.groupby(["event_id", "gene_id", "event_type"], dropna=False)
    event_summary = g.agg(
        max_event_total_TPM=("event_total_TPM", "max"),
        median_event_total_TPM=("event_total_TPM", "median"),
        n_samples_event_total_TPM_ge1=("event_total_TPM_ge1", "sum"),
        max_event_alt_TPM=("event_alt_TPM", "max"),
        median_event_alt_TPM=("event_alt_TPM", "median"),
        n_samples_event_alt_TPM_ge1=("event_alt_TPM_ge1", "sum"),
        max_event_non_alt_TPM=("event_non_alt_TPM", "max"),
        median_event_non_alt_TPM=("event_non_alt_TPM", "median"),
        n_samples_event_non_alt_TPM_ge1=("event_non_alt_TPM", lambda x: int((x >= 1.0).sum())),
    ).reset_index()

    # PSI summary (expression-qualified only)
    expr = long_df[long_df["expression_qualified"] == True]
    psi_g = expr.groupby("event_id").agg(
        PSI_max_expr_qualified=("PSI", "max"),
        PSI_min_expr_qualified=("PSI", "min"),
        n_samples_PSI_expr_qualified=("PSI", "count"),
        PSI_range_expr_qualified=("PSI", lambda x: float(x.max() - x.min()) if len(x) >= 1 else 0.0),
    ).reset_index()
    event_summary = event_summary.merge(psi_g, on="event_id", how="left")
    event_summary["PSI_range_expr_qualified"] = event_summary["PSI_range_expr_qualified"].fillna(0.0)
    event_summary["n_samples_PSI_expr_qualified"] = event_summary["n_samples_PSI_expr_qualified"].fillna(0).astype(int)

    cand_set = set(long_df.loc[long_df["pass_candidate_whole_gene_event"] == True, "event_id"].unique())
    event_summary["pass_candidate_whole_gene_event"] = event_summary["event_id"].isin(cand_set)
    event_summary.to_csv(outdir / "event_expression_summary.tsv", sep="\t", index=False)

    # ── Organ summary ──
    log_time("Building organ expression summary...")
    g_org = long_df.groupby(["event_id", "gene_id", "event_type", "Organ_name"], dropna=False)
    organ_summary = g_org.agg(
        n_samples_in_organ=("sample", "nunique"),
        tissue_median_event_total_TPM=("event_total_TPM", "median"),
        tissue_median_event_alt_TPM=("event_alt_TPM", "median"),
        tissue_median_event_non_alt_TPM=("event_non_alt_TPM", "median"),
        n_samples_expr_qualified=("expression_qualified", "sum"),
    ).reset_index()

    psi_org = expr.groupby(["event_id", "Organ_name"], dropna=False).agg(
        tissue_median_PSI_expr_qualified=("PSI", "median"),
    ).reset_index()
    organ_summary = organ_summary.merge(psi_org, on=["event_id", "Organ_name"], how="left")
    organ_summary.to_csv(outdir / "event_organ_expression_summary.tsv", sep="\t", index=False)

    # ── Organ-level summary ──
    log_time("Building organ-level summary...")
    organ_level_rows = []
    for event_id, group in organ_summary.groupby("event_id"):
        group = group.dropna(subset=["tissue_median_event_alt_TPM"])
        if group.empty:
            dominant = ""
        else:
            dominant = str(group.loc[group["tissue_median_event_alt_TPM"].idxmax(), "Organ_name"])

        psi_col = group["tissue_median_PSI_expr_qualified"].dropna()
        organ_level_rows.append({
            "event_id": event_id,
            "n_organs_event_total_TPM_ge1": int((group["tissue_median_event_total_TPM"] >= 1.0).sum()),
            "n_organs_event_alt_TPM_ge1": int((group["tissue_median_event_alt_TPM"] >= 1.0).sum()),
            "dominant_organ_by_event_alt_TPM": dominant,
            "max_organ_median_event_total_TPM": float(group["tissue_median_event_total_TPM"].max()) if not group.empty else np.nan,
            "max_organ_median_event_alt_TPM": float(group["tissue_median_event_alt_TPM"].max()) if not group.empty else np.nan,
            "organ_PSI_max": float(psi_col.max()) if len(psi_col) > 0 else np.nan,
            "organ_PSI_min": float(psi_col.min()) if len(psi_col) > 0 else np.nan,
            "organ_PSI_range": float(psi_col.max() - psi_col.min()) if len(psi_col) >= 2 else np.nan,
        })
    organ_level = pd.DataFrame(organ_level_rows)
    organ_level.to_csv(outdir / "event_organ_level_summary.tsv", sep="\t", index=False)

    # ── Group summary ──
    log_time("Building group expression summary...")
    g_grp = long_df.groupby(["event_id", "gene_id", "event_type", "group", "Organ_name", "Gender"], dropna=False)
    group_summary = g_grp.agg(
        n_samples_in_group=("sample", "nunique"),
        group_median_event_total_TPM=("event_total_TPM", "median"),
        group_median_event_alt_TPM=("event_alt_TPM", "median"),
        group_median_event_non_alt_TPM=("event_non_alt_TPM", "median"),
        n_samples_expr_qualified=("expression_qualified", "sum"),
    ).reset_index()

    psi_grp = expr.groupby(["event_id", "group"], dropna=False).agg(
        group_median_PSI_expr_qualified=("PSI", "median"),
    ).reset_index()
    group_summary = group_summary.merge(psi_grp, on=["event_id", "group"], how="left")
    group_summary.to_csv(outdir / "event_group_expression_summary.tsv", sep="\t", index=False)

    # ── JSON summary ──
    n_candidate = int(len(candidate_event_set))
    expr_json = {
        "n_total_events": int(long_df["event_id"].nunique()),
        "n_candidate_events": n_candidate,
        "n_common_samples": len(samples_common),
        "n_total_event_sample_rows": int(len(long_df)),
        "n_events_with_event_total_TPM_max_ge1": int((event_summary["max_event_total_TPM"] >= 1.0).sum()),
        "n_events_with_event_alt_TPM_max_ge1": int((event_summary["max_event_alt_TPM"] >= 1.0).sum()),
        "median_max_event_total_TPM": float(event_summary["max_event_total_TPM"].median()),
        "median_max_event_alt_TPM": float(event_summary["max_event_alt_TPM"].median()),
        "n_organs": int(organ_summary["Organ_name"].nunique()),
        "n_groups": int(group_summary["group"].nunique()),
        "output_files": {
            "event_sample_expression": "event_sample_expression.long.tsv",
            "event_expression_summary": "event_expression_summary.tsv",
            "event_organ_expression_summary": "event_organ_expression_summary.tsv",
            "event_organ_level_summary": "event_organ_level_summary.tsv",
            "event_group_expression_summary": "event_group_expression_summary.tsv",
        },
    }
    with open(outdir / "event_expression_summary.json", "w", encoding="utf-8") as fh:
        json.dump(expr_json, fh, indent=2, ensure_ascii=False, default=str)

    log_time("Batch 2 script 02 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
