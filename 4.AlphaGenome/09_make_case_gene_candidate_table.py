#!/usr/bin/env python3
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
"""Create internal representative case-event candidate tables.

Purpose:
  Rank representative event examples from finalized observed-vs-pseudo
  statistics, expression summaries, and support classes for figure selection,
  supplementary review, and IGV follow-up.

Required inputs:
  --analysis-dir containing statistics/observed_junction_support_classes.tsv,
  statistics/observed_vs_pseudo_paired_scores.tsv,
  statistics/event_level_paired_scores.tsv, and event_expression/ summary
  tables. Optional gene coordinates are read from --root-data.

Main outputs:
  case_event_candidates_all.tsv, focused candidate subset TSVs,
  case_event_candidates_igv_ready.tsv, case_event_candidate_summary.json, and
  README_case_event_candidates.md in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only ranks existing summary
  outputs and should not be interpreted as a new statistical test.

Selects representative events for figures, supplementary tables, and IGV follow-up.
Does not perform new statistical tests.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Optional

import numpy as np
import pandas as pd

# ── Scoring weights ──
EVENT_TYPE_SCORE = {"SE": 1.00, "A3": 0.95, "A5": 0.95, "RI": 0.90,
                    "AF": 0.75, "AL": 0.75, "MX": 0.70}


def log_time(msg: str) -> None:
    import datetime
    print(f"[{datetime.datetime.now().isoformat()}] {msg}", flush=True)


def complexity_penalty(n_juncs: int) -> float:
    if n_juncs <= 10:
        return 1.0
    elif n_juncs <= 20:
        return 0.85
    elif n_juncs <= 50:
        return 0.65
    return 0.40


def cap_norm(series: pd.Series, q: float = 0.99) -> pd.Series:
    """Cap at quantile q then normalize to [0,1]."""
    cap = series.quantile(q)
    if cap == 0:
        return pd.Series(0.0, index=series.index)
    clipped = series.clip(0, cap)
    return clipped / cap


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Build representative AlphaGenome case-event candidate tables")
    parser.add_argument(
        "--analysis-dir",
        required=True,
        type=Path,
        help="Analysis directory containing statistics/ and event_expression/ inputs",
    )
    parser.add_argument(
        "--root-data",
        type=Path,
        default=None,
        help="Root data directory containing optional candidate_gene_coordinates.tsv; defaults to ANALYSIS_DIR parent",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help="Output directory for case candidate files; defaults to ANALYSIS_DIR/case_candidates",
    )
    args = parser.parse_args(argv)

    base = args.analysis_dir
    root_data = args.root_data if args.root_data is not None else base.parent
    outdir = args.outdir if args.outdir is not None else base / "case_candidates"
    outdir.mkdir(parents=True, exist_ok=True)

    # ── Load inputs ──
    log_time("Loading inputs...")
    sc = pd.read_csv(base / "statistics/observed_junction_support_classes.tsv", sep="\t")
    paired = pd.read_csv(base / "statistics/observed_vs_pseudo_paired_scores.tsv", sep="\t")
    ev = pd.read_csv(base / "statistics/event_level_paired_scores.tsv", sep="\t")

    log_time(f"Support classes: {len(sc)} rows, event_level: {len(ev)} rows")

    # ── Gate: check required columns ──
    required_sc = ["junction_id", "event_id", "event_type", "alpha_junction_exact_match",
                   "alpha_junction_score_max_zero_imputed", "site_score_min_pm1bp", "support_class"]
    for c in required_sc:
        if c not in sc.columns:
            log_time(f"GATE FAIL: missing column {c} in support_classes")
            return 1

    # Load expression
    expr_path = base / "event_expression/event_expression_summary.tsv"
    organ_path = base / "event_expression/event_organ_level_summary.tsv"
    group_path = base / "event_expression/event_group_expression_summary.tsv"

    log_time(f"Expression file: {expr_path.name}")
    expr = pd.read_csv(expr_path, sep="\t", dtype=str)
    # Detect column names for expression
    expr_cols = list(expr.columns)
    alt_tpm_col = "max_event_alt_TPM" if "max_event_alt_TPM" in expr_cols else "event_alt_TPM_max"
    total_tpm_col = "max_event_total_TPM" if "max_event_total_TPM" in expr_cols else "event_total_TPM_max"
    psi_col = "PSI_range_expr_qualified"
    log_time(f"Using expression columns: alt={alt_tpm_col}, total={total_tpm_col}, psi={psi_col}")

    if organ_path.exists():
        organ = pd.read_csv(organ_path, sep="\t", dtype=str)
    else:
        organ = pd.DataFrame()

    # Optional: gene coords
    gene_coord_path = root_data / "candidate_gene_coordinates.tsv"
    gene_coords = None
    if gene_coord_path.exists():
        gene_coords = pd.read_csv(gene_coord_path, sep="\t", dtype=str)
        log_time("Loaded gene coordinates (optional)")

    # ── Build event-level candidate table ──
    log_time("Building event-level candidate table...")

    # Aggregate junction-level info per event
    # Pair expression columns
    expr_sub = expr[["event_id", alt_tpm_col, total_tpm_col, psi_col]].copy()
    expr_sub["event_id"] = expr_sub["event_id"].astype(str)
    for c in [alt_tpm_col, total_tpm_col]:
        expr_sub[c] = pd.to_numeric(expr_sub[c], errors="coerce")
    expr_sub[psi_col] = pd.to_numeric(expr_sub[psi_col], errors="coerce")
    expr_sub = expr_sub.rename(columns={alt_tpm_col: "event_alt_TPM_max",
                                        total_tpm_col: "event_total_TPM_max",
                                        psi_col: "PSI_range_expr_qualified"})

    # Aggregate per event from paired scores
    # Use paired table for junction-level aggregation
    pe = paired.groupby("event_id").agg(
        gene_id=("gene_id", "first"),
        locus_id=("locus_id", "first"),
        event_type_paired=("event_type", "first"),
        chrom=("chrom", "first"),
        strand=("strand", "first"),
        n_event_junctions=("junction_id", "size"),
        best_junction_id=("observed_alpha_junction_score_max_zero_imputed", "idxmax"),
        best_alpha_score=("observed_alpha_junction_score_max_zero_imputed", "max"),
        best_site_score=("observed_site_score_min_pm1bp", "max"),
        event_min_intron_start=("intron_start_0based", "min"),
        event_max_intron_end=("intron_end_0based", "max"),
        # Annotation class from junction set
        has_drs_novel=("junction_annotation_class", lambda x: (x == "drs_novel").any()),
        is_gencode_annotated=("junction_annotation_class", lambda x: (x == "gencode_annotated").any()),
        event_junction_sources=("event_junction_source", lambda x: ";".join(sorted(set(x.astype(str))))),
        n_event_junction_sources=("event_junction_source", "nunique"),
        event_junction_extraction=("event_junction_extraction_status", lambda x: ";".join(sorted(set(x.astype(str).fillna(""))))),
    ).reset_index()

    # Map junction_id to best score
    pe["best_junction_id_by_alpha_score"] = pe["best_junction_id"].apply(
        lambda idx: paired.loc[idx, "junction_id"] if idx in paired.index else "")

    # Add support class counts
    sc_counts = sc.groupby(["event_id", "support_class"]).size().unstack(fill_value=0).reset_index()
    for cl in ["A", "B", "C", "D"]:
        if cl not in sc_counts.columns:
            sc_counts[cl] = 0
    sc_counts["best_support_class"] = np.select(
        [sc_counts["A"] > 0, sc_counts["B"] > 0, sc_counts["C"] > 0],
        ["A", "B", "C"], default="D")

    pe = pe.merge(sc_counts[["event_id", "A", "B", "C", "D", "best_support_class"]], on="event_id", how="left")
    pe.fillna({"A": 0, "B": 0, "C": 0, "D": 0}, inplace=True)
    pe["A"] = pe["A"].astype(int)
    pe["B"] = pe["B"].astype(int)
    pe["C"] = pe["C"].astype(int)
    pe["D"] = pe["D"].astype(int)

    # Fractions
    pe["fraction_class_A"] = pe["A"] / pe["n_event_junctions"]
    pe["fraction_class_B"] = pe["B"] / pe["n_event_junctions"]
    pe["fraction_class_C"] = pe["C"] / pe["n_event_junctions"]

    # Merge event-level scores
    ev_merge = ev[["event_id", "event_observed_junction_score", "event_pseudo_junction_score",
                    "event_observed_site_score", "event_pseudo_site_score"]].copy()
    pe = pe.merge(ev_merge, on="event_id", how="left")
    pe["event_junction_score_delta"] = pe["event_observed_junction_score"] - pe["event_pseudo_junction_score"]
    pe["event_site_score_delta"] = pe["event_observed_site_score"] - pe["event_pseudo_site_score"]

    # Annotation
    pe["event_annotation_class"] = pe.apply(
        lambda r: "drs_novel" if r["has_drs_novel"] else ("gencode_annotated" if r["is_gencode_annotated"] else "unknown"), axis=1)

    # Merge expression
    pe["event_id"] = pe["event_id"].astype(str)
    pe = pe.merge(expr_sub, on="event_id", how="left")
    for c in ["event_alt_TPM_max", "event_total_TPM_max", "PSI_range_expr_qualified"]:
        if c not in pe.columns:
            pe[c] = np.nan

    # Merge organ dominant
    if not organ.empty and "dominant_organ_by_event_alt_TPM" in organ.columns:
        org_sub = organ[["event_id", "dominant_organ_by_event_alt_TPM"]].copy()
        org_sub["event_id"] = org_sub["event_id"].astype(str)
        pe = pe.merge(org_sub, on="event_id", how="left")
    else:
        pe["dominant_organ_by_event_alt_TPM"] = ""

    pe["dominant_group_by_event_alt_TPM"] = ""

    # ── Scoring ──
    log_time("Computing candidate scores...")

    # alpha_support_score
    pe["alpha_support_score"] = (
        0.50 * pe["fraction_class_A"] +
        0.25 * pe["fraction_class_C"] +
        0.25 * cap_norm(pe["event_observed_site_score"].fillna(0))
    )

    # expression_score
    pe["expression_score"] = 0.5 * cap_norm(np.log1p(pe["event_alt_TPM_max"].fillna(0)), 0.99) + \
                             0.5 * cap_norm(np.log1p(pe["event_total_TPM_max"].fillna(0)), 0.99)

    # psi_score
    psi_vals = pe["PSI_range_expr_qualified"].fillna(0).clip(0, 1)
    pe["psi_score"] = psi_vals

    # annotation_balance_score
    pe["annotation_balance_score"] = pe["event_annotation_class"].map(
        {"drs_novel": 1.0, "gencode_annotated": 0.5}).fillna(0.5)

    # event_type_score
    pe["event_type_score"] = pe["event_type_paired"].map(EVENT_TYPE_SCORE).fillna(0.5)

    # Composite
    pe["case_score"] = (
        0.30 * pe["alpha_support_score"] +
        0.25 * pe["expression_score"] +
        0.20 * pe["psi_score"] +
        0.15 * pe["event_type_score"] +
        0.10 * pe["annotation_balance_score"]
    )

    # Complexity penalty
    pe["junction_complexity_penalty"] = pe["n_event_junctions"].apply(complexity_penalty)
    pe["case_score_adjusted"] = pe["case_score"] * pe["junction_complexity_penalty"]

    # ── Flags ──
    log_time("Setting candidate flags...")
    pe["is_high_confidence_alpha_case"] = pe["best_support_class"].isin(["A"]) | (pe["fraction_class_A"] >= 0.5)
    pe["is_site_only_case"] = (pe["fraction_class_A"] == 0) & (pe["fraction_class_C"] > 0)
    pe["is_drs_novel_case"] = pe["event_annotation_class"] == "drs_novel"
    pe["is_annotation_control_case"] = pe["event_annotation_class"] == "gencode_annotated"
    pe["is_expression_supported"] = (pe["event_alt_TPM_max"].fillna(0) >= 1) | (pe["event_total_TPM_max"].fillna(0) >= 1)
    pe["is_psi_dynamic"] = pe["PSI_range_expr_qualified"].fillna(0) >= 0.2
    pe["is_high_PSI_range"] = pe["PSI_range_expr_qualified"].fillna(0) >= 0.5
    pe["is_figure_friendly"] = (pe["n_event_junctions"] <= 20) & pe["is_expression_supported"] & pe["best_support_class"].isin(["A", "C"])
    pe["is_complex_event"] = pe["n_event_junctions"] > 20
    pe["is_extreme_junction_rich_event"] = pe["n_event_junctions"] > 50

    # ── Case priority reasons ──
    def build_reasons(r):
        tags = []
        if r["best_support_class"] == "A":
            tags.append("strong_alpha_junction_support")
        if r["fraction_class_A"] > 0.5:
            tags.append("strong_splice_site_support")
        if r["is_site_only_case"]:
            tags.append("site_only_alpha_support")
        if r["event_alt_TPM_max"] and float(r["event_alt_TPM_max"]) >= 1:
            tags.append("high_event_alt_TPM")
        if r["event_total_TPM_max"] and float(r["event_total_TPM_max"]) >= 1:
            tags.append("high_event_total_TPM")
        if r["is_psi_dynamic"]:
            tags.append("broad_PSI_range")
        if r["is_drs_novel_case"]:
            tags.append("drs_novel")
        if r["is_annotation_control_case"]:
            tags.append("gencode_annotated_control")
        if r["is_figure_friendly"]:
            tags.append("figure_friendly_event_complexity")
        if r["is_complex_event"]:
            tags.append("junction_rich_event_caution")
        et = r["event_type_paired"]
        if et in EVENT_TYPE_SCORE:
            tags.append(f"representative_{et}")
        if r.get("dominant_organ_by_event_alt_TPM") and str(r["dominant_organ_by_event_alt_TPM"]) != "":
            tags.append("dominant_organ_available")
        return ";".join(tags)

    pe["case_priority_reason"] = pe.apply(build_reasons, axis=1)

    # ── Sort ──
    pe = pe.sort_values("case_score_adjusted", ascending=False).reset_index(drop=True)
    pe["rank"] = range(1, len(pe) + 1)

    # Columns to keep
    out_cols = [
        "rank", "gene_id", "locus_id", "event_id", "event_type_paired",
        "chrom", "strand",
        "event_annotation_class", "event_junction_sources", "event_junction_extraction",
        "n_event_junctions", "best_support_class", "fraction_class_A", "fraction_class_C",
        "best_junction_id_by_alpha_score", "best_alpha_score", "best_site_score",
        "event_observed_junction_score", "event_pseudo_junction_score", "event_junction_score_delta",
        "event_observed_site_score", "event_pseudo_site_score", "event_site_score_delta",
        "event_alt_TPM_max", "event_total_TPM_max", "PSI_range_expr_qualified",
        "dominant_organ_by_event_alt_TPM", "dominant_group_by_event_alt_TPM",
        "event_min_intron_start", "event_max_intron_end",
        "alpha_support_score", "expression_score", "psi_score",
        "event_type_score", "annotation_balance_score",
        "junction_complexity_penalty", "case_score", "case_score_adjusted",
        "is_high_confidence_alpha_case", "is_site_only_case", "is_drs_novel_case",
        "is_expression_supported", "is_psi_dynamic", "is_high_PSI_range",
        "is_figure_friendly", "is_complex_event", "is_extreme_junction_rich_event",
        "case_priority_reason",
    ]
    # Keep only columns that exist
    available_cols = [c for c in out_cols if c in pe.columns]
    pe_out = pe[available_cols].rename(columns={"event_type_paired": "event_type"})

    # ── Output: Full table ──
    pe_out.to_csv(outdir / "case_event_candidates_all.tsv", sep="\t", index=False)
    log_time(f"Full candidate table: {len(pe_out)} events")

    # ── Subset tables ──
    # Figure-friendly
    fig = pe_out[pe_out["is_figure_friendly"] == True].head(200)
    fig.to_csv(outdir / "case_event_candidates_figure_friendly.tsv", sep="\t", index=False)

    # By event type (top 20 each)
    et_dfs = []
    for et in sorted(pe_out["event_type"].dropna().unique()):
        et_sub = pe_out[pe_out["event_type"] == et].head(20)
        et_dfs.append(et_sub)
    pd.concat(et_dfs).to_csv(outdir / "case_event_candidates_by_event_type.tsv", sep="\t", index=False)

    # By annotation class (top 50 each)
    ann_dfs = []
    for ann in ["gencode_annotated", "drs_novel"]:
        a = pe_out[pe_out["event_annotation_class"] == ann].head(50)
        ann_dfs.append(a)
    pd.concat(ann_dfs).to_csv(outdir / "case_event_candidates_by_annotation_class.tsv", sep="\t", index=False)

    # Site-only
    site_only = pe_out[pe_out["is_site_only_case"] == True].head(100)
    site_only.to_csv(outdir / "case_event_candidates_site_only.tsv", sep="\t", index=False)

    # High Alpha support
    high_a = pe_out[pe_out["is_high_confidence_alpha_case"] == True].head(200)
    high_a.to_csv(outdir / "case_event_candidates_high_alpha_support.tsv", sep="\t", index=False)

    # Complex events
    complex_ev = pe_out[pe_out["is_complex_event"] == True]
    complex_ev.to_csv(outdir / "case_event_candidates_complex_events.tsv", sep="\t", index=False)

    # ── IGV-ready ──
    igv = pe_out[["rank", "gene_id", "event_id", "event_type", "chrom", "strand",
                   "event_min_intron_start", "event_max_intron_end",
                   "case_score_adjusted", "case_priority_reason"]].copy()
    igv["igv_start"] = (igv["event_min_intron_start"].astype(int) - 5000).clip(0)
    igv["igv_end"] = igv["event_max_intron_end"].astype(int) + 5000
    igv["igv_ucsc"] = igv.apply(lambda r: f"{r['chrom']}:{r['igv_start']}-{r['igv_end']}", axis=1)
    igv = igv.head(500)
    igv.to_csv(outdir / "case_event_candidates_igv_ready.tsv", sep="\t", index=False)

    # ── Summary JSON ──
    summary = {
        "n_total_candidate_events": int(len(pe_out)),
        "n_figure_friendly_candidates": int(pe_out["is_figure_friendly"].sum()),
        "n_high_alpha_support_candidates": int(pe_out["is_high_confidence_alpha_case"].sum()),
        "n_site_only_candidates": int(pe_out["is_site_only_case"].sum()),
        "n_drs_novel_candidates": int(pe_out["is_drs_novel_case"].sum()) if "is_drs_novel_case" in pe_out.columns else 0,
        "n_gencode_annotated_candidates": int(pe_out["is_annotation_control_case"].sum()) if "is_annotation_control_case" in pe_out.columns else int((pe_out["event_annotation_class"] == "gencode_annotated").sum()),
        "n_complex_events": int(pe_out["is_complex_event"].sum()) if "is_complex_event" in pe_out.columns else 0,
        "n_extreme_junction_rich_events": int(pe_out["is_extreme_junction_rich_event"].sum()) if "is_extreme_junction_rich_event" in pe_out.columns else 0,
        "event_type_counts": pe_out["event_type"].value_counts().to_dict(),
        "annotation_class_counts": pe_out["event_annotation_class"].value_counts().to_dict(),
        "support_class_counts": pe_out["best_support_class"].value_counts().to_dict(),
        "top_10_global": pe_out.head(10)[["rank", "gene_id", "event_id", "event_type",
                                            "case_score_adjusted", "case_priority_reason"]].to_dict("records"),
        "score_component_definitions": {
            "alpha_support_score": "0.50*fraction_A + 0.25*fraction_C + 0.25*norm(event_site_score)",
            "expression_score": "0.5*norm(log1p(alt_TPM)) + 0.5*norm(log1p(total_TPM))",
            "psi_score": "PSI_range clamped to [0,1]",
            "event_type_score": str(EVENT_TYPE_SCORE),
            "annotation_balance_score": "1.0 for drs_novel, 0.5 for gencode_annotated",
            "case_score": "0.30*alpha + 0.25*expr + 0.20*psi + 0.15*et + 0.10*annotation",
            "case_score_adjusted": "case_score * junction_complexity_penalty",
            "junction_complexity_penalty": "1.0/0.85/0.65/0.40 for n<=10/<=20/<=50/>50",
        },
        "output_file_paths": {
            "all": str(outdir / "case_event_candidates_all.tsv"),
            "figure_friendly": str(outdir / "case_event_candidates_figure_friendly.tsv"),
            "by_event_type": str(outdir / "case_event_candidates_by_event_type.tsv"),
            "by_annotation_class": str(outdir / "case_event_candidates_by_annotation_class.tsv"),
            "site_only": str(outdir / "case_event_candidates_site_only.tsv"),
            "high_alpha": str(outdir / "case_event_candidates_high_alpha_support.tsv"),
            "complex": str(outdir / "case_event_candidates_complex_events.tsv"),
            "igv": str(outdir / "case_event_candidates_igv_ready.tsv"),
        },
    }
    with open(outdir / "case_event_candidate_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=str)

    # ── README ──
    readme = f"""# Case Event Candidates

## Purpose
These candidates are **not** additional statistical tests. They are representative examples selected from the finalized Script 08 observed-vs-pseudo results.

## Selection criteria
- AlphaGenome support (Class A fraction, site support, junction score)
- Expression support (event_alt_TPM, event_total_TPM)
- PSI range (dynamic across samples)
- Interpretability (event type clarity, junction count)
- Balanced coverage (all event types, both annotated and novel)

## Junction-rich events
{summary['n_complex_events']} events have >20 junctions; {summary['n_extreme_junction_rich_events']} have >50.
These are flagged because transcript_symmetric_difference can produce many junctions per event.
They are retained for transparency but marked with caution.

## Suggested use
- Main figure examples: case_event_candidates_figure_friendly.tsv
- Supplementary examples: by_event_type / by_annotation_class
- IGV/browser follow-up: case_event_candidates_igv_ready.tsv
- Site-only examples: case_event_candidates_site_only.tsv
- Complex event transparency: case_event_candidates_complex_events.tsv

## Summary
- {summary['n_total_candidate_events']:,} total candidate events
- {summary['n_figure_friendly_candidates']:,} figure-friendly
- {summary['n_drs_novel_candidates']:,} DRS-novel
- {summary['n_gencode_annotated_candidates']:,} GENCODE-annotated
"""
    with open(outdir / "README_case_event_candidates.md", "w") as fh:
        fh.write(readme)

    # ── Print QC ──
    log_time("=== Script 09 QC ===")
    log_time(f"n_total_candidate_events: {summary['n_total_candidate_events']}")
    log_time(f"n_figure_friendly: {summary['n_figure_friendly_candidates']}")
    log_time(f"n_high_alpha: {summary['n_high_alpha_support_candidates']}")
    log_time(f"n_site_only: {summary['n_site_only_candidates']}")
    log_time(f"n_drs_novel: {summary['n_drs_novel_candidates']}")
    log_time(f"n_gencode_annotated: {summary['n_gencode_annotated_candidates']}")
    log_time(f"event_type_counts: {summary['event_type_counts']}")
    log_time(f"annotation_class_counts: {summary['annotation_class_counts']}")
    log_time(f"support_class_counts: {summary['support_class_counts']}")
    log_time("\nTop 20 global candidates:")
    for _, r in pe_out.head(20).iterrows():
        log_time(f"  {r['rank']:4d} {r['gene_id']:30s} {r['event_type']:3s} {str(r['event_annotation_class']):20s} "
                 f"A{r['best_support_class']} n={r['n_event_junctions']:3d} "
                 f"altTPM={float(r.get('event_alt_TPM_max',0)):.1f} "
                 f"score={r['case_score_adjusted']:.4f}")

    log_time("Script 09 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
