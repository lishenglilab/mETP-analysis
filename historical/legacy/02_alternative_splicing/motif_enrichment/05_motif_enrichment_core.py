#!/usr/bin/env python
"""Motif Enrichment Analysis — Phase 1 Fisher-only (DuckDB aggregation + Python Fisher/FDR).

Usage:
  # A1 only (RESCUE-ESE rescue_any debug):
  python historical/legacy/02_alternative_splicing/motif_enrichment/05_motif_enrichment_core.py --phase phase1 --fisher-only --debug-a1-only

  # Full Phase 1 Fisher:
  python historical/legacy/02_alternative_splicing/motif_enrichment/05_motif_enrichment_core.py --phase phase1 --fisher-only
"""

from __future__ import annotations

import argparse
import os
import logging
import re
import sys
import time
import warnings
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%H:%M:%S")
logger = logging.getLogger("enrichment")

# ── Constants ──────────────────────────────────────────────────────────

DEFAULT_RBP_FAMILY_MAP = {
    "SRSF1":"SRSF","SRSF2":"SRSF","SRSF3":"SRSF","SRSF4":"SRSF","SRSF5":"SRSF","SRSF6":"SRSF",
    "SRSF7":"SRSF","SRSF8":"SRSF","SRSF9":"SRSF","SRSF10":"SRSF","SRSF11":"SRSF","SRSF12":"SRSF",
    "HNRNPA1":"HNRNP","HNRNPA2B1":"HNRNP","HNRNPA3":"HNRNP","HNRNPAB":"HNRNP",
    "HNRNPC":"HNRNP","HNRNPCL1":"HNRNP","HNRNPD":"HNRNP","HNRNPDL":"HNRNP",
    "HNRNPF":"HNRNP","HNRNPH1":"HNRNP","HNRNPH2":"HNRNP","HNRNPH3":"HNRNP",
    "HNRNPK":"HNRNP","HNRNPL":"HNRNP","HNRNPLL":"HNRNP","HNRNPM":"HNRNP",
    "HNRNPR":"HNRNP","HNRNPU":"HNRNP","HNRNPA0":"HNRNP","HNRNPA1L2":"HNRNP",
    "RBFOX1":"RBFOX","RBFOX2":"RBFOX","RBFOX3":"RBFOX",
    "PTBP1":"PTBP","PTBP2":"PTBP","PTBP3":"PTBP",
    "MBNL1":"MBNL","MBNL2":"MBNL","MBNL3":"MBNL",
    "NOVA1":"NOVA","NOVA2":"NOVA","QKI":"QKI",
    "CELF1":"CELF","CELF2":"CELF","CELF3":"CELF","CELF4":"CELF","CELF5":"CELF","CELF6":"CELF",
    "ELAVL1":"ELAVL","ELAVL2":"ELAVL","ELAVL3":"ELAVL","ELAVL4":"ELAVL",
    "ESRP1":"ESRP","ESRP2":"ESRP","RBMX":"RBMX","TRA2A":"TRA2","TRA2B":"TRA2",
    "FUS":"FUS","TARDBP":"TARDBP","TIA1":"TIA","TIAL1":"TIA",
    "KHDRBS1":"KHDRBS","KHDRBS2":"KHDRBS","KHDRBS3":"KHDRBS",
    "KHSRP":"KHSRP","SFPQ":"SFPQ","PCBP1":"PCBP","PCBP2":"PCBP","PCBP3":"PCBP","PCBP4":"PCBP",
    "SF1":"SF1",
    "ELAV":"ELAVL","FOX-1":"RBFOX","SF2":"SRSF","TRA2":"TRA2",
    "RBMXL1":"RBMX","RBMXL2":"RBMX",
}

CONTRASTS = {
    "A1": {"positive": {"source_universe": "Universe1", "event_type": "SE", "region_type": "alt_exon_body"},
           "background": {"source_universe": "Universe2", "event_type": "constitutive_exon", "region_type": "constitutive_exon_body"},
           "database": "RESCUE-ESE"},
    "B1_CISBP": {"positive": {"source_universe": "Universe1", "event_type": "SE", "region_type": "alt_exon_body"},
                 "background": {"source_universe": "Universe2", "event_type": "constitutive_exon", "region_type": "constitutive_exon_body"},
                 "database": "CISBP-RNA"},
    "B2_CISBP": {"positive": {"source_universe": "Universe1", "event_type": "SE", "region_type": "upstream_flanking_intron_250"},
                 "background": {"source_universe": "Universe3", "event_type": "non_retained_intron", "region_type": "non_retained_intron_3prime_end_250"},
                 "database": "CISBP-RNA"},
    "B3_CISBP": {"positive": {"source_universe": "Universe1", "event_type": "SE", "region_type": "downstream_flanking_intron_250"},
                 "background": {"source_universe": "Universe3", "event_type": "non_retained_intron", "region_type": "non_retained_intron_5prime_end_250"},
                 "database": "CISBP-RNA"},
    "B1_ATTRACT": {"positive": {"source_universe": "Universe1", "event_type": "SE", "region_type": "alt_exon_body"},
                   "background": {"source_universe": "Universe2", "event_type": "constitutive_exon", "region_type": "constitutive_exon_body"},
                   "database": "ATtRACT"},
    "B2_ATTRACT": {"positive": {"source_universe": "Universe1", "event_type": "SE", "region_type": "upstream_flanking_intron_250"},
                   "background": {"source_universe": "Universe3", "event_type": "non_retained_intron", "region_type": "non_retained_intron_3prime_end_250"},
                   "database": "ATtRACT"},
    "B3_ATTRACT": {"positive": {"source_universe": "Universe1", "event_type": "SE", "region_type": "downstream_flanking_intron_250"},
                   "background": {"source_universe": "Universe3", "event_type": "non_retained_intron", "region_type": "non_retained_intron_5prime_end_250"},
                   "database": "ATtRACT"},
}

# ── Helpers ─────────────────────────────────────────────────────────────

def fisher_2x2(a, b, c, d):
    """Two-sided Fisher exact test. Returns (odds_ratio, p_value)."""
    if a + b == 0 or c + d == 0: return np.nan, np.nan
    try:
        return fisher_exact([[a, b], [c, d]], alternative="two-sided")
    except Exception:
        return np.nan, np.nan

def log2_or_pseudocount(a, b, c, d):
    try:
        return np.log2(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)))
    except (ZeroDivisionError, ValueError):
        return np.nan

def apply_fdr(df, p_col, fdr_col, group_cols=None):
    if len(df) == 0: return df
    if group_cols:
        df[fdr_col] = df.groupby(group_cols, group_keys=False)[p_col].transform(
            lambda x: pd.Series(multipletests(x.fillna(1.0), method="fdr_bh")[1], index=x.index)
            if len(x.dropna()) > 1 else x)
    else:
        _, fdr_vals, _, _ = multipletests(df[p_col].fillna(1.0), method="fdr_bh")
        df[fdr_col] = fdr_vals
    return df

def detect_rbp_gene_column(motif_df):
    candidates = ["rbp_name", "gene_name", "rbp_gene", "Gene_Name", "geneName", "rbp_names"]
    for c in candidates:
        if c in motif_df.columns: return c
    logger.error("RBP gene column not found. Available: %s", list(motif_df.columns))
    sys.exit(1)

def build_motif_rbp_long(motif_df, db_name, family_map_path, outdir):
    """Python-side: split multi-RBP genes, normalize to upper, join family map."""
    gene_col = detect_rbp_gene_column(motif_df)
    logger.info("  %s: RBP gene column = %s", db_name, gene_col)

    # Build/update family map (always call to merge new genes from this DB)
    fam = _build_family_map(motif_df, gene_col, outdir)

    # Detect delimiters
    vals = motif_df[gene_col].dropna().astype(str)
    delims = []
    for d in [";", ",", "/"]:
        if vals.str.contains(re.escape(d), regex=True).any(): delims.append(d)
    logger.info("  %s: delimiters detected = %s", db_name, delims if delims else ["none"])

    rows = []
    for _, row in motif_df.iterrows():
        raw = str(row[gene_col])
        if delims:
            genes = re.split("|".join(re.escape(d) for d in delims), raw)
        else:
            genes = [raw]
        for g in genes:
            g = g.strip()
            if not g: continue
            g_upper = g.upper()
            fam_row = fam[fam["rbp_gene_upper"] == g_upper]
            raw_family = fam_row["rbp_family"].values[0] if len(fam_row) > 0 else ""
            family = str(raw_family).strip() if pd.notna(raw_family) else ""
            has_fam = (pd.notna(raw_family) and str(raw_family).strip() != ""
                       and str(raw_family).strip().lower() not in {"nan", "none", "null"})
            rows.append({"motif_id": str(row.get("motif_id", row.get("matrix_id", ""))),
                         "motif_name": str(row.get("motif_name", "")),
                         "database_name": db_name,
                         "rbp_gene_original": g, "rbp_gene_upper": g_upper,
                         "rbp_family": family if has_fam else "",
                         "has_family_annotation": has_fam})
    return pd.DataFrame(rows)

def _build_family_map(motif_df, gene_col, outdir):
    """Generate/update RBP family map from default list, merging with existing if present."""
    # Collect all unique genes from this motif table
    vals = motif_df[gene_col].dropna().astype(str)
    new_genes = set()
    for raw in vals:
        for g in re.split("[;,/]", raw):
            g = g.strip()
            if g: new_genes.add(g.upper())

    map_path = Path(outdir) / "rbp_gene_to_family.manual_curated.tsv"

    # Load existing map if present, merge new genes
    if map_path.exists():
        existing = pd.read_csv(map_path, sep="\t")
        existing_genes = set(existing["rbp_gene_upper"])
        only_new = new_genes - existing_genes
        if only_new:
            new_rows = [{"rbp_gene_original": g, "rbp_gene_upper": g,
                         "rbp_family": DEFAULT_RBP_FAMILY_MAP.get(g, ""),
                         "family_annotation_source": "default_map" if g in DEFAULT_RBP_FAMILY_MAP else "unannotated",
                         "manual_review": "" if g in DEFAULT_RBP_FAMILY_MAP else "needs_review", "notes": ""}
                        for g in sorted(only_new)]
            existing = pd.concat([existing, pd.DataFrame(new_rows)], ignore_index=True)
            existing.to_csv(map_path, sep="\t", index=False)
            logger.info("  Updated family map with %d new genes: %s (%d total)", len(only_new), map_path, len(existing))
        return existing
    else:
        rows = [{"rbp_gene_original": g, "rbp_gene_upper": g,
                 "rbp_family": DEFAULT_RBP_FAMILY_MAP.get(g, ""),
                 "family_annotation_source": "default_map" if g in DEFAULT_RBP_FAMILY_MAP else "unannotated",
                 "manual_review": "" if g in DEFAULT_RBP_FAMILY_MAP else "needs_review", "notes": ""}
                for g in sorted(new_genes)]
        df = pd.DataFrame(rows)
        df.to_csv(map_path, sep="\t", index=False)
        logger.info("  Built family map: %s (%d genes)", map_path, len(df))
        return df

# ── A1: RESCUE-ESE rescue_any ──────────────────────────────────────────

def run_a1(args, meta_full, presence_path, metadata_path):
    """DuckDB aggregation + Python Fisher for RESCUE-ESE rescue_any."""
    logger.info("=" * 60)
    logger.info("A1: RESCUE-ESE rescue_any — U1 SE alt_exon_body vs U2 constitutive_exon_body")

    outdir = Path(args.outdir) / "phase1_primary"
    outdir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    t0 = time.time()

    # 1. Build contrast_sequence_sets: eligible sequences with actual_length >= 6
    logger.info("  Building contrast_sequence_sets_A1...")
    con.execute(f"""
        CREATE TABLE meta AS
        SELECT sequence_id, source_universe, event_type, region_type, region_class,
               gene_id, CAST(actual_length AS DOUBLE) AS actual_length,
               CAST(gc_content AS DOUBLE) AS gc_content, strand, chrom,
               start_0based, end_0based, start_1based, end_1based,
               CASE WHEN CAST(actual_length AS DOUBLE) < 30 THEN 'evaluable_short_6_29'
                    ELSE 'evaluable_normal_ge30' END AS sequence_evaluability_status
        FROM read_csv_auto('{metadata_path}', sep='\\t', header=true, all_varchar=true)
        WHERE TRY_CAST(actual_length AS DOUBLE) >= 6
    """)

    # A1 positive and background sets
    pos_cond = "source_universe = 'Universe1' AND event_type = 'SE' AND region_type = 'alt_exon_body' AND region_class = 'exonic'"
    bg_cond = "source_universe = 'Universe2' AND event_type = 'constitutive_exon' AND region_type = 'constitutive_exon_body' AND region_class = 'exonic'"

    con.execute(f"""
        CREATE TABLE contrast_sets AS
        SELECT sequence_id, 'positive' AS grp, 'A1' AS contrast_id,
               actual_length, gc_content, gene_id, sequence_evaluability_status
        FROM meta WHERE {pos_cond}
        UNION ALL
        SELECT sequence_id, 'background' AS grp, 'A1' AS contrast_id,
               actual_length, gc_content, gene_id, sequence_evaluability_status
        FROM meta WHERE {bg_cond}
    """)

    pos_total = con.execute("SELECT COUNT(DISTINCT sequence_id) FROM contrast_sets WHERE grp='positive'").fetchone()[0]
    bg_total = con.execute("SELECT COUNT(DISTINCT sequence_id) FROM contrast_sets WHERE grp='background'").fetchone()[0]
    logger.info("  pos_total=%d, bg_total=%d", pos_total, bg_total)

    if pos_total == 0 or bg_total == 0:
        logger.warning("  SKIPPED_EMPTY_SET")
        con.close(); return None, None, None

    # 2. rescue_present: sequences with any RESCUE-ESE hit
    logger.info("  Building rescue_present...")
    con.execute(f"""
        CREATE TABLE rescue_present AS
        SELECT DISTINCT sequence_id
        FROM read_csv_auto('{presence_path}', sep='\\t', header=true, all_varchar=true)
        WHERE database_name = 'RESCUE-ESE'
    """)
    n_hit = con.execute("SELECT COUNT(*) FROM rescue_present").fetchone()[0]
    logger.info("  rescue_present sequences: %d", n_hit)

    # 3. present_counts via INNER JOIN
    logger.info("  Computing present_counts...")
    pos_present = con.execute("""
        SELECT COUNT(DISTINCT cs.sequence_id) FROM contrast_sets cs
        INNER JOIN rescue_present rp ON cs.sequence_id = rp.sequence_id
        WHERE cs.grp = 'positive'
    """).fetchone()[0]
    bg_present = con.execute("""
        SELECT COUNT(DISTINCT cs.sequence_id) FROM contrast_sets cs
        INNER JOIN rescue_present rp ON cs.sequence_id = rp.sequence_id
        WHERE cs.grp = 'background'
    """).fetchone()[0]

    pos_absent = pos_total - pos_present
    bg_absent = bg_total - bg_present
    logger.info("  pos_present=%d, pos_absent=%d, bg_present=%d, bg_absent=%d",
                 pos_present, pos_absent, bg_present, bg_absent)

    # 4. Fisher test
    or_raw, p_val = fisher_2x2(pos_present, pos_absent, bg_present, bg_absent)
    log2or = log2_or_pseudocount(pos_present, pos_absent, bg_present, bg_absent)
    pos_freq = pos_present / pos_total if pos_total > 0 else 0
    bg_freq = bg_present / bg_total if bg_total > 0 else 0

    logger.info("  Fisher: OR=%.4f, p=%.4e, log2OR_pseudo=%.4f", or_raw if or_raw else 0, p_val if p_val else 1, log2or if log2or else 0)

    rescue_df = pd.DataFrame([{
        "contrast_id": "A1", "database_name": "RESCUE-ESE",
        "feature_level": "rescue_any", "feature_id": "RESCUE_ESE_ANY",
        "feature_name": "RESCUE_ESE_ANY", "analysis_unit": "sequence",
        "positive_total": pos_total, "background_total": bg_total,
        "positive_present": pos_present, "background_present": bg_present,
        "positive_absent": pos_absent, "background_absent": bg_absent,
        "positive_frequency": round(pos_freq, 6), "background_frequency": round(bg_freq, 6),
        "frequency_difference": round(pos_freq - bg_freq, 6),
        "odds_ratio_raw": round(or_raw, 6) if not np.isnan(or_raw) else np.nan,
        "log2_or_pseudocount": round(log2or, 6) if not np.isnan(log2or) else np.nan,
        "p_value_two_sided_fisher": p_val if not np.isnan(p_val) else np.nan,
        "fdr_within_database_contrast": np.nan,
        "fdr_global_same_feature_level": np.nan,
        "main_plot_candidate": False, "notes": "",
    }])

    # Since A1 has only 1 test, FDR = p_value (single test)
    rescue_df["fdr_within_database_contrast"] = rescue_df["p_value_two_sided_fisher"]
    rescue_df["fdr_global_same_feature_level"] = rescue_df["p_value_two_sided_fisher"]

    rescue_df["main_plot_candidate"] = (
        (rescue_df["log2_or_pseudocount"] > 0) & (rescue_df["fdr_within_database_contrast"] < 0.05) &
        (rescue_df["log2_or_pseudocount"] >= 0.5) & (rescue_df["positive_present"] >= 10))

    rescue_path = outdir / "rescue_ese_primary_enrichment.tsv"
    rescue_df.to_csv(rescue_path, sep="\t", index=False)
    logger.info("  -> %s", rescue_path)

    # 5. Hit density
    logger.info("  Computing hit density...")
    con.execute(f"""
        CREATE TABLE density_raw AS
        SELECT pm.sequence_id, CAST(pm.hit_count AS DOUBLE) AS hit_count, pm.motif_id,
               cs.grp AS grp, cs.actual_length, cs.gene_id, cs.sequence_evaluability_status
        FROM read_csv_auto('{presence_path}', sep='\\t', header=true, all_varchar=true) pm
        JOIN contrast_sets cs ON pm.sequence_id = cs.sequence_id
        WHERE pm.database_name = 'RESCUE-ESE'
    """)

    # Per-sequence aggregations
    seq_agg = con.execute("""
        SELECT sequence_id, grp, actual_length, gene_id, sequence_evaluability_status,
               SUM(hit_count) AS hit_count, COUNT(DISTINCT motif_id) AS distinct_hexamers
        FROM density_raw GROUP BY sequence_id, grp, actual_length, gene_id, sequence_evaluability_status
    """).df()

    # Add sequences with 0 hits
    all_seqs = con.execute("SELECT sequence_id, grp, actual_length, gene_id, sequence_evaluability_status FROM contrast_sets WHERE contrast_id='A1'").df()
    density = all_seqs.merge(seq_agg, on=["sequence_id", "grp", "actual_length", "gene_id", "sequence_evaluability_status"], how="left")
    density["hit_count"] = density["hit_count"].fillna(0)
    density = density.rename(columns={"grp": "group", "distinct_hexamers": "distinct_rescue_hexamer_count"})
    density["distinct_rescue_hexamer_count"] = density["distinct_rescue_hexamer_count"].fillna(0).astype(int)
    density["hit_density_per_kb"] = np.where(
        density["actual_length"].astype(float) > 0,
        density["hit_count"].astype(float) / density["actual_length"].astype(float) * 1000.0, 0.0)

    # Add metadata columns
    meta_cols = con.execute("SELECT sequence_id, source_universe, event_type, region_type FROM meta").df()
    density = density.merge(meta_cols, on="sequence_id", how="left")
    density["contrast_id"] = "A1"

    density_path = outdir / "rescue_ese_hit_density.tsv"
    density.to_csv(density_path, sep="\t", index=False)
    logger.info("  -> %s (%d rows)", density_path, len(density))
    logger.info("     no-hit sequences: %d", (density["hit_count"] == 0).sum())

    # Hit density summary
    dsum = density.groupby("group").agg(
        n_sequences=("sequence_id", "nunique"),
        n_evaluable_sequences=("sequence_id", "count"),
        median_hit_density_per_kb=("hit_density_per_kb", "median"),
        mean_hit_density_per_kb=("hit_density_per_kb", "mean"),
        p25_hit_density_per_kb=("hit_density_per_kb", lambda x: x.quantile(0.25)),
        p75_hit_density_per_kb=("hit_density_per_kb", lambda x: x.quantile(0.75)),
        min_hit_density_per_kb=("hit_density_per_kb", "min"),
        max_hit_density_per_kb=("hit_density_per_kb", "max"),
    ).reset_index()
    dsum["contrast_id"] = "A1"
    dsum_path = outdir / "rescue_ese_hit_density_summary.tsv"
    dsum.to_csv(dsum_path, sep="\t", index=False)
    logger.info("  -> %s", dsum_path)

    con.close()
    elapsed = time.time() - t0
    logger.info("A1 complete in %.1fs", elapsed)
    return rescue_df, density, dsum


# ── B1/B2/B3: RBP enrichment (DuckDB aggregation) ──────────────────────

def _display_pval(val):
    """Convert numeric p-value to display string, handling underflow."""
    if val is None or (isinstance(val, float) and np.isnan(val)): return ""
    if val == 0.0: return "p < 2.2e-16"
    return f"{val:.2e}"

def _display_fdr(val):
    if val is None or (isinstance(val, float) and np.isnan(val)): return ""
    if val == 0.0: return "FDR < 2.2e-16"
    return f"{val:.2e}"

def flag_zero_counts(args):
    """Add zero_both_groups and log2_or_interpretable to all Fisher result tables."""
    outdir = Path(args.outdir) / "phase1_primary"
    tables = ["rescue_ese_primary_enrichment.tsv", "rbp_motif_sequence_level_enrichment.tsv",
              "rbp_gene_sequence_level_enrichment.tsv", "rbp_family_sequence_level_enrichment.tsv"]
    for fname in tables:
        fpath = outdir / fname
        if not fpath.exists(): continue
        df = pd.read_csv(fpath, sep="\t")
        if "positive_present" not in df.columns: continue
        df["zero_both_groups"] = (df["positive_present"] == 0) & (df["background_present"] == 0)
        df["log2_or_interpretable"] = ~df["zero_both_groups"]
        # Update notes for zero-both rows
        mask = df["zero_both_groups"]
        if mask.any():
            if "notes" in df.columns:
                existing = df.loc[mask, "notes"].fillna("").astype(str)
                df.loc[mask, "notes"] = existing + ("; " if existing.astype(bool).any() else "") + \
                    "positive_present and background_present are both zero; log2_or_pseudocount is driven entirely by Haldane correction and carries no statistical information"
            # Force main_plot_candidate False
            if "main_plot_candidate" in df.columns:
                df.loc[mask, "main_plot_candidate"] = False
        df.to_csv(fpath, sep="\t", index=False)
        logger.info("Flagged zero-counts in %s: %d rows", fname, mask.sum())


def run_b1_logistic(args, presence_path, metadata_path, motif_dfs):
    """B1 length/GC-adjusted logistic regression for RBP gene and family levels."""
    try:
        import statsmodels.api as sm
        from sklearn.linear_model import LogisticRegression
        from scipy.stats import norm as scipy_norm
    except ImportError as e:
        logger.error("Missing package for logistic regression: %s", e)
        logger.error("Install: micromamba install -p ... statsmodels scikit-learn")
        return None

    logger.info("=" * 60)
    logger.info("B1 length/GC-adjusted logistic regression")

    outdir = Path(args.outdir) / "phase1_primary"
    outdir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()

    # Build B1 sequence sets
    con.execute(f"""
        CREATE TABLE meta_logit AS
        SELECT sequence_id, source_universe, event_type, region_type,
               CAST(actual_length AS DOUBLE) AS actual_length,
               CAST(gc_content AS DOUBLE) AS gc_content
        FROM read_csv_auto('{metadata_path}', sep='\\t', header=true, all_varchar=true)
        WHERE TRY_CAST(actual_length AS DOUBLE) >= 6
    """)
    con.execute("""
        CREATE TABLE b1_seqs AS
        SELECT sequence_id, 1 AS grp, actual_length, gc_content FROM meta_logit
        WHERE source_universe='Universe1' AND event_type='SE' AND region_type='alt_exon_body'
        UNION ALL
        SELECT sequence_id, 0 AS grp, actual_length, gc_content FROM meta_logit
        WHERE source_universe='Universe2' AND event_type='constitutive_exon' AND region_type='constitutive_exon_body'
    """)
    n_pos = con.execute("SELECT COUNT(*) FROM b1_seqs WHERE grp=1").fetchone()[0]
    n_bg = con.execute("SELECT COUNT(*) FROM b1_seqs WHERE grp=0").fetchone()[0]
    logger.info("  B1: pos=%d, bg=%d", n_pos, n_bg)

    # Build motif_rbp_long
    all_long = []
    for db_name in ["CISBP-RNA", "ATtRACT"]:
        mdf = motif_dfs[db_name]
        fam_path = Path(args.outdir) / "rbp_gene_to_family.manual_curated.tsv"
        long_df = build_motif_rbp_long(mdf, db_name, fam_path, args.outdir)
        all_long.append(long_df)
    motif_rbp_long = pd.concat(all_long, ignore_index=True)
    con.execute("CREATE TABLE motif_rbp_long AS SELECT * FROM motif_rbp_long")

    # Presence
    con.execute(f"""
        CREATE TABLE presence AS
        SELECT sequence_id, database_name, motif_id
        FROM read_csv_auto('{presence_path}', sep='\\t', header=true, all_varchar=true)
        WHERE database_name IN ('CISBP-RNA', 'ATtRACT')
    """)

    logit_rows = []

    for feature_level, feat_sql in [
        ("rbp_gene", """
            SELECT DISTINCT p.sequence_id, p.database_name, m.rbp_gene_upper AS feature_id
            FROM presence p JOIN motif_rbp_long m ON p.motif_id=m.motif_id AND p.database_name=m.database_name
        """),
        ("rbp_family", """
            SELECT DISTINCT p.sequence_id, p.database_name, m.rbp_family AS feature_id
            FROM presence p JOIN motif_rbp_long m ON p.motif_id=m.motif_id AND p.database_name=m.database_name
            WHERE m.has_family_annotation AND m.rbp_family IS NOT NULL AND m.rbp_family != ''
        """),
    ]:
        # Feature universe
        if feature_level == "rbp_gene":
            fu = con.execute("SELECT DISTINCT database_name, rbp_gene_upper AS feature_id FROM motif_rbp_long").df()
        else:
            fu = con.execute("SELECT DISTINCT database_name, rbp_family AS feature_id FROM motif_rbp_long WHERE has_family_annotation AND rbp_family IS NOT NULL AND rbp_family != ''").df()

        logger.info("  %s-level: %d features", feature_level, len(fu))

        # Get feature hits
        con.execute("DROP TABLE IF EXISTS feat_hits")
        con.execute(f"CREATE TABLE feat_hits AS {feat_sql}")
        feat_hits = con.execute("""
            SELECT fh.database_name, fh.feature_id, fh.sequence_id, b.grp, b.actual_length, b.gc_content
            FROM feat_hits fh JOIN b1_seqs b ON fh.sequence_id = b.sequence_id
        """).df()

        # Per-feature logistic regression
        for db_name in ["CISBP-RNA", "ATtRACT"]:
            db_features = fu[fu["database_name"] == db_name]
            for _, frow in db_features.iterrows():
                fid = frow["feature_id"]
                sub = feat_hits[(feat_hits["database_name"] == db_name) & (feat_hits["feature_id"] == fid)]
                pos_pres = int((sub["grp"] == 1).sum())
                bg_pres = int((sub["grp"] == 0).sum())
                pos_abs = n_pos - pos_pres
                bg_abs = n_bg - bg_pres

                # Build full dataset (hits + non-hits)
                all_seq_df = con.execute("SELECT sequence_id, grp, actual_length, gc_content FROM b1_seqs").df()
                all_seq_df["motif_present"] = all_seq_df["sequence_id"].isin(set(sub["sequence_id"])).astype(int)

                # Skip check
                present_total = pos_pres + bg_pres
                absent_total = pos_abs + bg_abs
                if present_total < 5 or absent_total < 5:
                    logit_rows.append({
                        "contrast_id": "B1", "database_name": db_name, "feature_level": feature_level,
                        "feature_id": fid, "feature_name": fid, "analysis_unit": "sequence",
                        "n_sequences_used": len(all_seq_df), "n_positive": n_pos, "n_background": n_bg,
                        "positive_present": pos_pres, "background_present": bg_pres,
                        "positive_absent": pos_abs, "background_absent": bg_abs,
                        "coef_group": np.nan, "odds_ratio_adjusted": np.nan,
                        "p_value_group": np.nan, "fdr_within_database_contrast": np.nan,
                        "model_status": "skipped_low_count", "solver_used": "skipped",
                        "model_runtime_seconds": 0.0,
                        "notes": "skipped because present_total < 5 or absent_total < 5",
                    })
                    continue

                # Logistic regression
                t_start = time.time()
                model_status = "ok"
                solver_used = "statsmodels_glm_binomial"
                notes = "solver=statsmodels_glm_binomial"
                coef_grp = np.nan
                or_adj = np.nan
                p_val = np.nan

                try:
                    X = all_seq_df[["grp", "actual_length", "gc_content"]].copy()
                    X = sm.add_constant(X)
                    y = all_seq_df["motif_present"]
                    model = sm.GLM(y, X, family=sm.families.Binomial()).fit()
                    coef_grp = model.params["grp"]
                    or_adj = np.exp(coef_grp)
                    p_val = model.pvalues["grp"]
                except Exception:
                    # Fallback to sklearn
                    try:
                        lr = LogisticRegression(penalty=None, solver="lbfgs", max_iter=200)
                        lr.fit(X[["grp", "actual_length", "gc_content"]], y)
                        coef_grp = lr.coef_[0][0]  # grp is first feature
                        or_adj = np.exp(coef_grp)
                        solver_used = "sklearn_lbfgs_unpenalized"
                        # Hessian SE
                        p_hat = lr.predict_proba(X[["grp", "actual_length", "gc_content"]])[:, 1]
                        W = p_hat * (1 - p_hat)
                        Xa = np.column_stack([np.ones(len(X)), X[["grp", "actual_length", "gc_content"]].values])
                        info = Xa.T @ np.diag(W) @ Xa
                        cov = np.linalg.inv(info)
                        se = np.sqrt(np.diag(cov))
                        se_grp = se[1]  # grp is index 1 (after intercept)
                        if np.isfinite(se_grp) and se_grp > 0:
                            z = coef_grp / se_grp
                            p_val = 2 * scipy_norm.sf(abs(z))
                            notes = "solver=sklearn_lbfgs_unpenalized; p-value computed from Hessian approximation"
                        else:
                            p_val = np.nan
                            notes = "solver=sklearn_lbfgs_unpenalized; p-value unavailable because Hessian-based SE failed"
                    except Exception:
                        model_status = "skipped_separation_or_nonconvergence"
                        solver_used = "skipped"
                        notes = "skipped because of separation or nonconvergence"

                runtime = time.time() - t_start
                logit_rows.append({
                    "contrast_id": "B1", "database_name": db_name, "feature_level": feature_level,
                    "feature_id": fid, "feature_name": fid, "analysis_unit": "sequence",
                    "n_sequences_used": len(all_seq_df), "n_positive": n_pos, "n_background": n_bg,
                    "positive_present": pos_pres, "background_present": bg_pres,
                    "positive_absent": pos_abs, "background_absent": bg_abs,
                    "coef_group": round(coef_grp, 6) if np.isfinite(coef_grp) else np.nan,
                    "odds_ratio_adjusted": round(or_adj, 6) if np.isfinite(or_adj) else np.nan,
                    "p_value_group": p_val if (p_val is not None and (not isinstance(p_val, float) or np.isfinite(p_val))) else np.nan,
                    "fdr_within_database_contrast": np.nan,
                    "model_status": model_status, "solver_used": solver_used,
                    "model_runtime_seconds": round(runtime, 3), "notes": notes,
                })

    con.close()

    logit_df = pd.DataFrame(logit_rows)

    # Add p_value_display and fdr_display
    logit_df["p_value_display"] = logit_df["p_value_group"].apply(_display_pval)
    logit_df["fdr_display"] = ""  # placeholder, filled after FDR

    # Apply FDR only to valid p-values within each db×level
    for db in ["CISBP-RNA", "ATtRACT"]:
        for fl in ["rbp_gene", "rbp_family"]:
            mask = (logit_df["database_name"] == db) & (logit_df["feature_level"] == fl) & logit_df["p_value_group"].notna()
            if mask.sum() > 1:
                vals = logit_df.loc[mask, "p_value_group"].values
                _, fdr_vals, _, _ = multipletests(vals, method="fdr_bh")
                logit_df.loc[mask, "fdr_within_database_contrast"] = fdr_vals

    # Fill fdr_display and add underflow notes
    logit_df["fdr_display"] = logit_df["fdr_within_database_contrast"].apply(_display_fdr)
    underflow_mask = logit_df["p_value_group"] == 0.0
    if underflow_mask.any():
        existing = logit_df.loc[underflow_mask, "notes"].fillna("").astype(str)
        logit_df.loc[underflow_mask, "notes"] = existing + ("; " if (existing != "").any() else "") + \
            "p-value underflowed to 0.0 in double precision; report as p < 2.2e-16"

    logit_path = outdir / "length_gc_adjusted_logistic_summary.tsv"
    logit_df.to_csv(logit_path, sep="\t", index=False)
    logger.info("  -> %s (%d rows)", logit_path, len(logit_df))
    logger.info("  model_status: %s", dict(logit_df["model_status"].value_counts()))
    logger.info("  solver_used: %s", dict(logit_df["solver_used"].value_counts()))
    return logit_df


def _regenerate_06_and_08_qc(args, motif_rbp_long, attract_file_used):
    """Regenerate 06 and 08 QC files with real RBP gene/family counts."""
    outdir = Path(args.outdir) / "precheck"
    # 06
    rows_06 = []
    for db_name in sorted(motif_rbp_long["database_name"].unique()):
        sub = motif_rbp_long[motif_rbp_long["database_name"] == db_name]
        all_genes = set(sub["rbp_gene_upper"].unique())
        annotated = set(sub[sub["has_family_annotation"]]["rbp_gene_upper"].unique())
        unannotated = all_genes - annotated
        rows_06.append({
            "database_name": db_name, "rbp_gene_column_used": "",
            "n_rbp_genes_total": len(all_genes),
            "n_rbp_genes_with_family_annotation": len(annotated),
            "n_rbp_genes_without_family_annotation": len(unannotated),
            "unannotated_rbp_genes": ";".join(sorted(unannotated)),
            "family_annotation_source_summary": "default_map_with_aliases",
            "actual_split_delimiters_detected": "",
            "n_motifs_with_multiple_rbp_genes": 0, "n_motifs_with_multiple_families": 0,
        })
    pd.DataFrame(rows_06).to_csv(outdir / "06_rbp_family_annotation_qc.tsv", sep="\t", index=False)
    # 08
    rows_08 = []
    for db_name in sorted(motif_rbp_long["database_name"].unique()):
        sub = motif_rbp_long[motif_rbp_long["database_name"] == db_name]
        n_motifs = sub["motif_id"].nunique()
        n_genes = sub["rbp_gene_upper"].nunique()
        n_fams = sub[sub["has_family_annotation"]]["rbp_family"].nunique()
        multi_gene = sub.groupby("motif_id")["rbp_gene_upper"].nunique()
        n_multi_gene = int((multi_gene > 1).sum())
        fam_sub = sub[sub["has_family_annotation"]]
        multi_fam = fam_sub.groupby("motif_id")["rbp_family"].nunique() if len(fam_sub) > 0 else pd.Series(dtype=int)
        n_multi_fam = int((multi_fam > 1).sum()) if len(multi_fam) > 0 else 0
        rows_08.append({
            "database_name": db_name,
            "motif_table_used": attract_file_used if db_name == "ATtRACT" else f"{db_name.lower()}_splicing_rbp_motifs.tsv",
            "n_motifs": n_motifs, "n_rbp_genes": n_genes, "n_rbp_families": n_fams,
            "n_motifs_with_multiple_rbp_genes": n_multi_gene,
            "n_motifs_with_multiple_families": n_multi_fam,
            "rbp_gene_column_used": "", "actual_split_delimiters_detected": "", "notes": "",
        })
    pd.DataFrame(rows_08).to_csv(outdir / "08_database_motif_count_qc.tsv", sep="\t", index=False)
    logger.info("Regenerated 06 and 08 QC files")


def run_rbp_enrichment(args, meta_full, presence_path, motif_dfs, attract_file_used, metadata_path):
    """DuckDB aggregation + Python Fisher for CISBP/ATtRACT motif/gene/family enrichment."""
    logger.info("=" * 60)
    logger.info("B1/B2/B3: RBP motif enrichment — DuckDB aggregation")
    t0 = time.time()

    outdir = Path(args.outdir) / "phase1_primary"
    outdir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()

    # Load metadata with eligible filter
    con.execute(f"""
        CREATE TABLE meta AS
        SELECT sequence_id, source_universe, event_type, region_type, region_class,
               gene_id, CAST(actual_length AS DOUBLE) AS actual_length,
               CAST(gc_content AS DOUBLE) AS gc_content,
               CASE WHEN CAST(actual_length AS DOUBLE) < 30 THEN 'evaluable_short_6_29'
                    ELSE 'evaluable_normal_ge30' END AS sequence_evaluability_status
        FROM read_csv_auto('{metadata_path}', sep='\\t', header=true, all_varchar=true)
        WHERE TRY_CAST(actual_length AS DOUBLE) >= 6
    """)
    logger.info("  Metadata eligible: %d", con.execute("SELECT COUNT(*) FROM meta").fetchone()[0])

    # Build contrast_sequence_sets for all RBP contrasts
    logger.info("  Building contrast_sequence_sets...")
    union_parts = []
    for cid, cdef in CONTRASTS.items():
        if cdef["database"] not in ("CISBP-RNA", "ATtRACT"): continue
        for grp, query in [("positive", cdef["positive"]), ("background", cdef["background"])]:
            conds = " AND ".join(f"{k} = '{v}'" for k, v in query.items())
            union_parts.append(
                f"SELECT sequence_id, '{cid}' AS contrast_id, '{grp}' AS grp, "
                f"'{cdef['database']}' AS database_name, actual_length, gc_content, "
                f"gene_id, sequence_evaluability_status FROM meta WHERE {conds}")

    con.execute(f"CREATE TABLE contrast_sets AS {' UNION ALL '.join(union_parts)}")
    n_cs = con.execute("SELECT COUNT(*) FROM contrast_sets").fetchone()[0]
    logger.info("  contrast_sets: %d rows", n_cs)

    # Log each contrast totals
    for cid, cdef in CONTRASTS.items():
        if cdef["database"] not in ("CISBP-RNA", "ATtRACT"): continue
        pos = con.execute(f"SELECT COUNT(DISTINCT sequence_id) FROM contrast_sets WHERE contrast_id='{cid}' AND grp='positive'").fetchone()[0]
        bg = con.execute(f"SELECT COUNT(DISTINCT sequence_id) FROM contrast_sets WHERE contrast_id='{cid}' AND grp='background'").fetchone()[0]
        logger.info("  %s: pos=%d, bg=%d", cid, pos, bg)

    # Build motif_rbp_long in Python, upload to DuckDB
    all_long = []
    for db_name in ["CISBP-RNA", "ATtRACT"]:
        mdf = motif_dfs[db_name]
        fam_path = Path(args.outdir) / "rbp_gene_to_family.manual_curated.tsv"
        long_df = build_motif_rbp_long(mdf, db_name, fam_path, args.outdir)
        all_long.append(long_df)
    motif_rbp_long = pd.concat(all_long, ignore_index=True)
    logger.info("  motif_rbp_long: %d rows", len(motif_rbp_long))

    con.execute("CREATE TABLE motif_rbp_long AS SELECT * FROM motif_rbp_long")
    n_motifs = con.execute("SELECT COUNT(DISTINCT motif_id) FROM motif_rbp_long").fetchone()[0]
    n_genes = con.execute("SELECT COUNT(DISTINCT rbp_gene_upper) FROM motif_rbp_long").fetchone()[0]
    n_fams = con.execute("SELECT COUNT(DISTINCT rbp_family) FROM motif_rbp_long WHERE has_family_annotation").fetchone()[0]
    logger.info("  features: %d motifs, %d genes, %d families", n_motifs, n_genes, n_fams)

    # Load presence matrix (only CISBP + ATtRACT)
    con.execute(f"""
        CREATE TABLE presence AS
        SELECT sequence_id, database_name, motif_id, CAST(hit_count AS DOUBLE) AS hit_count
        FROM read_csv_auto('{presence_path}', sep='\\t', header=true, all_varchar=true)
        WHERE database_name IN ('CISBP-RNA', 'ATtRACT')
    """)
    logger.info("  presence rows: %d", con.execute("SELECT COUNT(*) FROM presence").fetchone()[0])

    # Compute totals per contrast × database
    logger.info("  Computing totals...")
    totals = con.execute("""
        SELECT contrast_id, database_name, grp, COUNT(DISTINCT sequence_id) AS total_count
        FROM contrast_sets
        GROUP BY contrast_id, database_name, grp
    """).df()
    logger.info("  totals: %d rows", len(totals))

    all_final = []

    for feature_level, feature_sql, feature_universe_sql, out_fname in [
        ("motif_id",
         "SELECT sequence_id, m.database_name, m.motif_id, 'motif_id' AS feature_level, m.motif_id AS feature_id, m.motif_id AS feature_name FROM presence p JOIN motif_rbp_long m ON p.motif_id = m.motif_id AND p.database_name = m.database_name",
         "SELECT DISTINCT database_name, 'motif_id' AS feature_level, motif_id AS feature_id, motif_id AS feature_name FROM motif_rbp_long",
         "rbp_motif_sequence_level_enrichment.tsv"),

        ("rbp_gene",
         "SELECT sequence_id, m.database_name, m.motif_id, 'rbp_gene' AS feature_level, m.rbp_gene_upper AS feature_id, m.rbp_gene_upper AS feature_name FROM presence p JOIN motif_rbp_long m ON p.motif_id = m.motif_id AND p.database_name = m.database_name",
         "SELECT DISTINCT database_name, 'rbp_gene' AS feature_level, rbp_gene_upper AS feature_id, rbp_gene_upper AS feature_name FROM motif_rbp_long",
         "rbp_gene_sequence_level_enrichment.tsv"),

        ("rbp_family",
         "SELECT sequence_id, m.database_name, m.motif_id, 'rbp_family' AS feature_level, m.rbp_family AS feature_id, m.rbp_family AS feature_name FROM presence p JOIN motif_rbp_long m ON p.motif_id = m.motif_id AND p.database_name = m.database_name WHERE m.has_family_annotation = TRUE AND m.rbp_family IS NOT NULL AND TRIM(CAST(m.rbp_family AS VARCHAR)) <> '' AND LOWER(TRIM(CAST(m.rbp_family AS VARCHAR))) NOT IN ('nan', 'none', 'null')",
         "SELECT DISTINCT database_name, 'rbp_family' AS feature_level, rbp_family AS feature_id, rbp_family AS feature_name FROM motif_rbp_long WHERE has_family_annotation = TRUE AND rbp_family IS NOT NULL AND TRIM(CAST(rbp_family AS VARCHAR)) <> '' AND LOWER(TRIM(CAST(rbp_family AS VARCHAR))) NOT IN ('nan', 'none', 'null')",
         "rbp_family_sequence_level_enrichment.tsv"),
    ]:
        logger.info("  --- Feature level: %s ---", feature_level)

        # feature_universe (unique features per database)
        fu = con.execute(feature_universe_sql).df()
        logger.info("  feature_universe: %d rows", len(fu))

        # present_counts: contrast_sets JOIN feature_hits, GROUP BY
        present_counts = con.execute(f"""
            SELECT cs.contrast_id, fh.database_name, fh.feature_level,
                   fh.feature_id, fh.feature_name, cs.grp,
                   COUNT(DISTINCT cs.sequence_id) AS present_count
            FROM contrast_sets cs
            INNER JOIN ({feature_sql}) fh
              ON cs.sequence_id = fh.sequence_id AND cs.database_name = fh.database_name
            GROUP BY cs.contrast_id, fh.database_name, fh.feature_level,
                     fh.feature_id, fh.feature_name, cs.grp
        """).df()
        logger.info("  present_counts: %d rows", len(present_counts))

        # final_counts: feature_universe × totals, LEFT JOIN present_counts
        final = fu.merge(totals, on="database_name", how="inner")
        final = final.merge(present_counts, on=["contrast_id", "database_name", "feature_level",
                                                 "feature_id", "feature_name", "grp"], how="left")
        final["present_count"] = final["present_count"].fillna(0).astype(int)

        # Pivot to get pos/bg present
        pos_pc = final[final["grp"] == "positive"][["contrast_id", "database_name", "feature_level",
                                                      "feature_id", "feature_name", "present_count"]].rename(
            columns={"present_count": "positive_present"})
        bg_pc = final[final["grp"] == "background"][["contrast_id", "database_name", "feature_level",
                                                       "feature_id", "feature_name", "present_count"]].rename(
            columns={"present_count": "background_present"})

        # Merge with totals for pos/bg
        pos_tot = totals[totals["grp"] == "positive"][["contrast_id", "database_name", "total_count"]].rename(
            columns={"total_count": "positive_total"})
        bg_tot = totals[totals["grp"] == "background"][["contrast_id", "database_name", "total_count"]].rename(
            columns={"total_count": "background_total"})

        fc = fu.merge(pos_tot, on="database_name", how="inner")
        fc = fc.merge(bg_tot, on=["contrast_id", "database_name"], how="inner")
        fc = fc.merge(pos_pc, on=["contrast_id", "database_name", "feature_level", "feature_id", "feature_name"], how="left")
        fc = fc.merge(bg_pc, on=["contrast_id", "database_name", "feature_level", "feature_id", "feature_name"], how="left")
        fc["positive_present"] = fc["positive_present"].fillna(0).astype(int)
        fc["background_present"] = fc["background_present"].fillna(0).astype(int)
        fc["positive_absent"] = fc["positive_total"] - fc["positive_present"]
        fc["background_absent"] = fc["background_total"] - fc["background_present"]
        logger.info("  final_counts: %d rows", len(fc))

        # Python Fisher + FDR
        logger.info("  Computing Fisher tests...")
        t1 = time.time()
        for i, row in fc.iterrows():
            a, b, c, d = row["positive_present"], row["positive_absent"], row["background_present"], row["background_absent"]
            or_val, p_val = fisher_2x2(a, b, c, d)
            fc.at[i, "odds_ratio_raw"] = round(or_val, 6) if not np.isnan(or_val) else np.nan
            fc.at[i, "p_value_two_sided_fisher"] = p_val if not np.isnan(p_val) else np.nan
            fc.at[i, "log2_or_pseudocount"] = round(log2_or_pseudocount(a, b, c, d), 6)
            fc.at[i, "positive_frequency"] = round(a / row["positive_total"], 6) if row["positive_total"] > 0 else 0
            fc.at[i, "background_frequency"] = round(c / row["background_total"], 6) if row["background_total"] > 0 else 0
        fc["frequency_difference"] = fc["positive_frequency"] - fc["background_frequency"]
        fc["analysis_unit"] = "sequence"
        fc["main_plot_candidate"] = False

        # FDR
        fc = apply_fdr(fc, "p_value_two_sided_fisher", "fdr_within_database_contrast",
                       ["database_name", "contrast_id", "feature_level"])
        fc = apply_fdr(fc, "p_value_two_sided_fisher", "fdr_global_same_feature_level",
                       ["database_name", "feature_level"])

        fc["main_plot_candidate"] = (
            (fc["log2_or_pseudocount"] > 0) & (fc["fdr_within_database_contrast"] < 0.05) &
            (fc["log2_or_pseudocount"] >= 0.5) & (fc["positive_present"] >= 10))

        elapsed_fisher = time.time() - t1
        logger.info("  Fisher: %.1fs, %d main_plot_candidates", elapsed_fisher, fc["main_plot_candidate"].sum())

        # Write
        out_path = outdir / out_fname
        fc.to_csv(out_path, sep="\t", index=False)
        logger.info("  -> %s", out_path)
        all_final.append(fc)

    # Regenerate 06 and 08 with real counts from motif_rbp_long
    _regenerate_06_and_08_qc(args, motif_rbp_long, attract_file_used)

    con.close()
    elapsed = time.time() - t0
    logger.info("RBP enrichment complete in %.1fs", elapsed)
    return all_final


# ── main_plot_candidates ───────────────────────────────────────────────

def run_a1b_density_test(args):
    """A1b: RESCUE-ESE hit density comparison — Mann-Whitney U test."""
    logger.info("=" * 60)
    logger.info("A1b: RESCUE-ESE hit density comparison — Mann-Whitney U")
    from scipy.stats import mannwhitneyu

    outdir = Path(args.outdir) / "phase1_primary"
    density_path = outdir / "rescue_ese_hit_density.tsv"
    if not density_path.exists():
        logger.error("rescue_ese_hit_density.tsv not found — run Phase 1 Fisher first")
        return

    density = pd.read_csv(density_path, sep="\t")
    # Filter evaluable only
    density = density[density["sequence_evaluability_status"] != "not_evaluable_lt6"]
    density["hit_density_per_kb"] = pd.to_numeric(density["hit_density_per_kb"], errors="coerce")
    density = density.dropna(subset=["hit_density_per_kb"])

    pos = density[density["group"] == "positive"]["hit_density_per_kb"]
    bg = density[density["group"] == "background"]["hit_density_per_kb"]

    n_pos, n_bg = len(pos), len(bg)
    logger.info("  positive_n=%d, background_n=%d", n_pos, n_bg)

    result = mannwhitneyu(pos, bg, alternative="two-sided")

    med_pos = pos.median()
    med_bg = bg.median()
    mean_pos = pos.mean()
    mean_bg = bg.mean()
    p25_pos, p75_pos = pos.quantile(0.25), pos.quantile(0.75)
    p25_bg, p75_bg = bg.quantile(0.25), bg.quantile(0.75)

    logger.info("  median_pos=%.4f, median_bg=%.4f, median_diff=%.4f", med_pos, med_bg, med_pos - med_bg)
    logger.info("  mean_pos=%.4f, mean_bg=%.4f, mean_diff=%.4f", mean_pos, mean_bg, mean_pos - mean_bg)
    logger.info("  U=%.1f, p=%.4e", result.statistic, result.pvalue)

    # Underflow handling
    p_val = result.pvalue
    if p_val == 0.0:
        p_display = "p < 2.2e-16"
        underflow_note = "p-value underflowed to 0.0 in double precision; report as p < 2.2e-16. "
    else:
        p_display = f"{p_val:.2e}"
        underflow_note = ""

    test_df = pd.DataFrame([{
        "contrast_id": "A1", "database_name": "RESCUE-ESE",
        "metric": "hit_density_per_kb",
        "positive_n": n_pos, "background_n": n_bg,
        "median_positive": round(med_pos, 4), "median_background": round(med_bg, 4),
        "mean_positive": round(mean_pos, 4), "mean_background": round(mean_bg, 4),
        "p25_positive": round(p25_pos, 4), "p75_positive": round(p75_pos, 4),
        "p25_background": round(p25_bg, 4), "p75_background": round(p75_bg, 4),
        "median_difference": round(med_pos - med_bg, 4),
        "mean_difference": round(mean_pos - mean_bg, 4),
        "u_statistic": round(result.statistic, 1),
        "p_value_two_sided_wilcoxon": p_val,
        "p_value_display": p_display,
        "fdr_within_metric": p_val,
        "test_name": "two-sided Mann-Whitney U / Wilcoxon rank-sum",
        "notes": underflow_note +
                 "Only evaluable sequences used. not_evaluable_lt6 excluded. "
                 "fdr_within_metric equals p_value because only one density contrast was tested. "
                 "Density comparison is secondary/descriptive and does not replace RBP motif enrichment analysis.",
    }])
    test_path = outdir / "rescue_ese_hit_density_test.tsv"
    test_df.to_csv(test_path, sep="\t", index=False)
    logger.info("  -> %s", test_path)


def _update_readme(args):
    readme_path = Path(args.outdir) / "README_motif_enrichment.md"
    content = """# Motif Enrichment Analysis — Mus musculus / mm39 ONT DRS

## Overview
This is motif enrichment analysis (not motif scanning). Upstream scanning results from safe FIMO/RESCUE-ESE pipeline.

## Methods
Motif enrichment was assessed using two-sided Fisher's exact tests. Odds ratios and log2 odds ratios were reported to indicate the direction of effect. For visualization, log2 odds ratios were calculated using a Haldane-Anscombe correction, in which 0.5 was added to all four cells of the 2x2 contingency table; Fisher's exact test p-values were computed using the original uncorrected counts. Main summary plots focused on enriched motifs with log2 odds ratio > 0, within-database within-contrast FDR < 0.05, log2 odds ratio >= 0.5, and at least 10 positive sequences containing the motif.

## RESCUE-ESE: any-presence and hit density
RESCUE-ESE rescue_any was retained as a descriptive saturation check because nearly all exon-derived windows contained at least one RESCUE-ESE hexamer. RESCUE-ESE hit density was used as a secondary ESE burden metric.

Hit density was defined as the total number of RESCUE-ESE motif occurrences per kilobase:

    hit_density_per_kb = total RESCUE-ESE hit_count / actual_length * 1000

hit_count represents the total position-level occurrence count across all RESCUE-ESE hexamers, not the number of distinct RESCUE-ESE hexamer types.

Hit density was compared between groups using a two-sided Wilcoxon rank-sum / Mann-Whitney U test, not Fisher's exact test.

fdr_within_metric equals p_value in the current A1b result because only one RESCUE-ESE density contrast was tested.

RESCUE-ESE hit density results are secondary/descriptive and do not replace the primary CISBP-RNA / ATtRACT RBP motif enrichment analysis.

"Because the any-presence metric for RESCUE-ESE hexamers was nearly saturated across exon-derived windows, we additionally quantified RESCUE-ESE burden as the total number of RESCUE-ESE motif occurrences per kilobase. Differences in RESCUE-ESE hit density between DRS-defined cassette exons and constitutive exons were evaluated using a two-sided Wilcoxon rank-sum test (p < 2.2e-16; p-value underflowed to 0.0 in double precision). The density analysis was considered a secondary descriptive comparison, whereas CISBP-RNA and ATtRACT RBP motif enrichment was used as the main analysis of splicing-related regulatory motif patterns."

## B1 Length/GC Adjustment
B1 exon-body Fisher results are unadjusted sequence-level comparisons and are strongly affected by exon-length differences (SE alt_exon_body median ~112 bp vs constitutive exon_body median ~718 bp). Therefore, length/GC-adjusted logistic regression was added as a robustness analysis for B1. B1 depletion patterns should not be interpreted as direct motif depletion unless supported by adjusted analyses.

"Because SE exon-body windows and constitutive exon backgrounds differed substantially in length, unadjusted sequence-level Fisher tests for B1 were interpreted descriptively. We therefore fitted length/GC-adjusted logistic regression models for B1 at RBP-gene and RBP-family levels, using motif presence as the response and group, sequence length and GC content as predictors. Statsmodels GLM Binomial was used when possible; computationally slow or unstable models were handled using an unpenalized sklearn lbfgs fallback, with p-values reported only when Hessian-based standard errors could be estimated."

## Zero-Count Haldane Artifact
Rows with positive_present = 0 and background_present = 0 contain no observed motif occurrences in either group. Their log2 odds ratios are driven entirely by the Haldane-Anscombe pseudocount and carry no statistical information; Fisher's exact test p-value = 1.0. These rows are retained in supplementary tables for completeness (marked zero_both_groups=True, log2_or_interpretable=False) but excluded from main-plot candidates."

## B1 Adjusted Result
B1 length/GC-adjusted logistic regression showed that all successfully fitted RBP family-level models had adjusted OR < 1, indicating systematic lower exon-body RBP motif presence in SE exons compared with constitutive exons after controlling for sequence length and GC content. This pattern should be interpreted together with B2/B3 flanking-intron motif enrichment, rather than as absence of splicing regulation.

## Display of Underflowed p-values
Logistic p-values or FDR values that underflowed to 0.0 in double precision are displayed as "p < 2.2e-16" or "FDR < 2.2e-16" for reporting. Numeric fields retain 0.0 for machine readability.

## RBP Family Annotation
Alias gene names were mapped to canonical families: ELAV→ELAVL, FOX-1→RBFOX, SF2→SRSF, TRA2→TRA2, RBMXL1→RBMX, RBMXL2→RBMX. NaN, empty, "none", and "null" rbp_family values are excluded from family-level feature_hits and enrichment outputs.

## CISBP-RNA / ATtRACT RBP motif enrichment
For CISBP-RNA and ATtRACT motifs, enrichment was assessed at motif-ID, RBP-gene and RBP-family levels. RBP family annotation was performed using upper-case normalized RBP gene symbols to harmonize mouse-style and human-style gene names across databases. Benjamini-Hochberg correction was performed separately within each database, contrast, analysis unit and feature level. A per-database global FDR across all contrasts within the same feature level was also reported as a conservative reference.

## Key Parameters
- FDR correction: BH within database/contrast/feature_level, plus global per-database same-feature-level
- main_plot_candidate: log2OR > 0, FDR < 0.05, log2OR >= 0.5, positive_present >= 10
- Not evaluable: actual_length < 6 bp (excluded from all layers)
- RESCUE-ESE primary metric: rescue_any (any-presence), with hit density as secondary burden metric
- Density test: two-sided Wilcoxon rank-sum / Mann-Whitney U

## Output Files
- phase1_primary/rescue_ese_primary_enrichment.tsv
- phase1_primary/rescue_ese_hit_density.tsv
- phase1_primary/rescue_ese_hit_density_summary.tsv
- phase1_primary/rescue_ese_hit_density_test.tsv
- phase1_primary/rbp_motif_sequence_level_enrichment.tsv
- phase1_primary/rbp_gene_sequence_level_enrichment.tsv
- phase1_primary/rbp_family_sequence_level_enrichment.tsv
- phase1_primary/main_plot_candidates.tsv
"""
    with open(readme_path, "w") as fh:
        fh.write(content)
    logger.info("README updated: %s", readme_path)


def build_main_plot_candidates(rescue_df, rbp_dfs, outdir):
    logger.info("Building main_plot_candidates.tsv...")
    source_map = {
        "rescue_ese_primary_enrichment.tsv": "rescue_ese_primary_enrichment.tsv",
        "rbp_motif_sequence_level_enrichment.tsv": "rbp_motif_sequence_level_enrichment.tsv",
        "rbp_gene_sequence_level_enrichment.tsv": "rbp_gene_sequence_level_enrichment.tsv",
        "rbp_family_sequence_level_enrichment.tsv": "rbp_family_sequence_level_enrichment.tsv",
    }
    candidates = []
    if rescue_df is not None and len(rescue_df) > 0:
        sub = rescue_df[rescue_df["main_plot_candidate"] == True].copy()
        if len(sub) > 0:
            sub["source_file"] = "rescue_ese_primary_enrichment.tsv"
            candidates.append(sub)
    if rbp_dfs:
        for i, df in enumerate(rbp_dfs):
            if df is None or len(df) == 0: continue
            sub = df[df["main_plot_candidate"] == True].copy()
            if len(sub) > 0:
                fname = list(source_map.keys())[i + 1] if i + 1 < len(source_map) else f"source_{i}"
                sub["source_file"] = fname
                candidates.append(sub)

    cols = ["source_file", "contrast_id", "database_name", "feature_level", "feature_id",
            "feature_name", "analysis_unit", "positive_total", "background_total",
            "positive_present", "background_present", "positive_frequency", "background_frequency",
            "odds_ratio_raw", "log2_or_pseudocount", "p_value_two_sided_fisher",
            "fdr_within_database_contrast", "fdr_global_same_feature_level",
            "main_plot_candidate", "zero_both_groups", "log2_or_interpretable"]
    if candidates:
        merged = pd.concat(candidates, ignore_index=True)
        # Fill missing columns with defaults
        for c in cols:
            if c not in merged.columns:
                if c in ("zero_both_groups", "log2_or_interpretable"):
                    merged[c] = (merged["positive_present"] == 0) & (merged["background_present"] == 0)
                    if c == "log2_or_interpretable":
                        merged[c] = ~merged["zero_both_groups"]
                else:
                    merged[c] = ""
        merged = merged[cols]
    else:
        merged = pd.DataFrame(columns=cols)
    merged.to_csv(Path(outdir) / "phase1_primary" / "main_plot_candidates.tsv", sep="\t", index=False)
    logger.info("main_plot_candidates: %d rows", len(merged))


# ── Main ────────────────────────────────────────────────────────────────

def run_a3_a5_ri_extension(args, presence_path, metadata_path, motif_dfs):
    """C1-C4: A3SS/A5SS/RI supplementary event-class enrichment with event-level dedup."""
    import re as _re
    logger.info("=" * 60)
    logger.info("A3/A5/RI EVENT EXTENSION (C1-C4)")
    outdir = Path(args.outdir) / "phase1_event_extension"
    precheck_dir = outdir / "precheck"
    outdir.mkdir(parents=True, exist_ok=True)
    precheck_dir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    t0 = time.time()

    # ── Precheck: metadata unique values ──
    con.execute(f"""
        CREATE TABLE meta AS SELECT * FROM read_csv_auto('{metadata_path}', sep='\\t', header=true, all_varchar=true)
    """)
    uniq_vals = {}
    for col in ["source_universe", "event_type", "region_type", "region_class"]:
        vals = con.execute(f"SELECT DISTINCT {col} FROM meta ORDER BY {col}").fetchall()
        uniq_vals[col] = [v[0] for v in vals if v[0]]
    pd.DataFrame([{"column": k, "unique_values": ";".join(str(x) for x in v)} for k, v in uniq_vals.items()]
                 ).to_csv(precheck_dir / "event_extension_metadata_unique_values.tsv", sep="\t", index=False)

    # ── Contrast definitions ──
    contrasts_ext = {
        "C1_A3SS_acceptor_intronic": {
            "positive": {"source_universe": "Universe1", "event_type": "A3",
                         "region_types": ["proximal_intronic_250_acceptor_1", "proximal_intronic_250_acceptor_2"]},
            "background": {"source_universe": "Universe3", "event_type": "non_retained_intron",
                           "region_type": "non_retained_intron_3prime_end_250"},
            "needs_event_id": True,
        },
        "C2_A5SS_donor_intronic": {
            "positive": {"source_universe": "Universe1", "event_type": "A5",
                         "region_types": ["proximal_intronic_250_donor_1", "proximal_intronic_250_donor_2"]},
            "background": {"source_universe": "Universe3", "event_type": "non_retained_intron",
                           "region_type": "non_retained_intron_5prime_end_250"},
            "needs_event_id": True,
        },
        "C3_RI_5prime_intronic": {
            "positive": {"source_universe": "Universe1", "event_type": "RI",
                         "region_type": "retained_intron_5prime_end_250"},
            "background": {"source_universe": "Universe3", "event_type": "non_retained_intron",
                           "region_type": "non_retained_intron_5prime_end_250"},
            "needs_event_id": False,
        },
        "C4_RI_3prime_intronic": {
            "positive": {"source_universe": "Universe1", "event_type": "RI",
                         "region_type": "retained_intron_3prime_end_250"},
            "background": {"source_universe": "Universe3", "event_type": "non_retained_intron",
                           "region_type": "non_retained_intron_3prime_end_250"},
            "needs_event_id": False,
        },
    }

    # ── Build contrast_sequence_sets with analysis_unit_id ──
    # Check if event_id column exists for C1/C2
    has_event_id = "event_id" in [r[0] for r in con.execute("DESCRIBE meta").fetchall()]
    logger.info("  event_id column present: %s", has_event_id)

    contrast_avail = []
    all_contrast_sets_sql = []

    for cid, cdef in contrasts_ext.items():
        pos_q = cdef["positive"]
        bg_q = cdef["background"]

        # Positive
        if "region_types" in pos_q:
            rt_list = "', '".join(pos_q["region_types"])
            pos_cond = f"""source_universe='{pos_q['source_universe']}' AND event_type='{pos_q['event_type']}'
                            AND region_type IN ('{rt_list}') AND TRY_CAST(actual_length AS DOUBLE) >= 6"""
        else:
            pos_cond = f"""source_universe='{pos_q['source_universe']}' AND event_type='{pos_q['event_type']}'
                            AND region_type='{pos_q['region_type']}' AND TRY_CAST(actual_length AS DOUBLE) >= 6"""
        bg_cond = f"""source_universe='{bg_q['source_universe']}' AND event_type='{bg_q['event_type']}'
                       AND region_type='{bg_q['region_type']}' AND TRY_CAST(actual_length AS DOUBLE) >= 6"""

        pos_n = con.execute(f"SELECT COUNT(*) FROM meta WHERE {pos_cond}").fetchone()[0]
        bg_n = con.execute(f"SELECT COUNT(*) FROM meta WHERE {bg_cond}").fetchone()[0]

        # Determine analysis_unit_id
        needs_eid = cdef.get("needs_event_id", False)
        if needs_eid and not has_event_id:
            status = "SKIPPED_NO_EVENT_ID"
            au_pos_n = au_bg_n = 0
        elif pos_n == 0 or bg_n == 0:
            status = "SKIPPED_REGION_NOT_AVAILABLE"
            au_pos_n = au_bg_n = 0
        else:
            status = "PASS"
            # analysis_unit_id for positive: event_id if available, else sequence_id
            # analysis_unit_id for background: chrom:start-end:strand:region_type or sequence_id
            if needs_eid and has_event_id:
                pos_au = "event_id"
                bg_au = "COALESCE(NULLIF(CONCAT(chrom, ':', start_1based, '-', end_1based, ':', strand, ':', region_type), ''), sequence_id)"
            else:
                pos_au = "sequence_id"
                bg_au = "sequence_id"
            au_pos_n = con.execute(f"SELECT COUNT(DISTINCT {pos_au}) FROM meta WHERE {pos_cond}").fetchone()[0]
            au_bg_n = con.execute(f"SELECT COUNT(DISTINCT {bg_au}) FROM meta WHERE {bg_cond}").fetchone()[0]

            # Build SQL for contrast_sets
            pos_sql = f"""SELECT '{cid}' AS contrast_id, {pos_au} AS analysis_unit_id, sequence_id,
                           'positive' AS grp, TRY_CAST(actual_length AS DOUBLE) AS actual_length,
                           TRY_CAST(gc_content AS DOUBLE) AS gc_content, gene_id, event_id, event_type, region_type
                        FROM meta WHERE {pos_cond}"""
            bg_sql = f"""SELECT '{cid}' AS contrast_id, {bg_au} AS analysis_unit_id, sequence_id,
                          'background' AS grp, TRY_CAST(actual_length AS DOUBLE) AS actual_length,
                          TRY_CAST(gc_content AS DOUBLE) AS gc_content, gene_id,
                          COALESCE(event_id, '') AS event_id, event_type, region_type
                       FROM meta WHERE {bg_cond}"""
            all_contrast_sets_sql.append(pos_sql)
            all_contrast_sets_sql.append(bg_sql)

        contrast_avail.append({
            "contrast_id": cid, "positive_sequence_n_raw": pos_n, "background_sequence_n_raw": bg_n,
            "positive_analysis_unit_n": au_pos_n, "background_analysis_unit_n": au_bg_n,
            "required_positive_region_types": str(pos_q.get("region_types", pos_q.get("region_type", ""))),
            "required_background_region_type": str(bg_q.get("region_type", "")),
            "missing_region_types": "",
            "background_analysis_unit_strategy": "coordinate_window_id",
            "contrast_status": status,
            "notes": "event_level_dedup" if needs_eid and status == "PASS" else "",
        })
        logger.info("  %s: pos_seq=%d, bg_seq=%d, pos_au=%d, bg_au=%d, status=%s", cid, pos_n, bg_n, au_pos_n, au_bg_n, status)

    pd.DataFrame(contrast_avail).to_csv(precheck_dir / "event_extension_contrast_availability.tsv", sep="\t", index=False)

    if not all_contrast_sets_sql:
        logger.error("No contrasts available — exiting")
        con.close(); return

    # Create contrast_sets table
    union_sql = " UNION ALL ".join(all_contrast_sets_sql)
    con.execute(f"CREATE TABLE contrast_sets AS {union_sql}")
    n_cs = con.execute("SELECT COUNT(*) FROM contrast_sets").fetchone()[0]
    logger.info("  contrast_sets: %d rows", n_cs)

    # ── Build motif_rbp_long ──
    all_long = []
    for db_name in ["CISBP-RNA", "ATtRACT"]:
        mdf = motif_dfs[db_name]
        fam_path = Path(args.outdir) / "rbp_gene_to_family.manual_curated.tsv"
        long_df = build_motif_rbp_long(mdf, db_name, fam_path, args.outdir)
        all_long.append(long_df)
    motif_rbp_long = pd.concat(all_long, ignore_index=True)
    con.execute("CREATE TABLE motif_rbp_long AS SELECT * FROM motif_rbp_long")

    # ── Load presence ──
    con.execute(f"""
        CREATE TABLE presence AS SELECT sequence_id, database_name, motif_id
        FROM read_csv_auto('{presence_path}', sep='\\t', header=true, all_varchar=true)
        WHERE database_name IN ('CISBP-RNA', 'ATtRACT')
    """)

    # ── Totals per contrast × group ──
    totals = con.execute("""
        SELECT contrast_id, grp, COUNT(DISTINCT analysis_unit_id) AS total_count
        FROM contrast_sets GROUP BY contrast_id, grp
    """).df()
    logger.info("  totals: %d rows", len(totals))

    all_ext_results = []

    for feature_level, feat_sql, fu_sql, out_fname in [
        ("motif_id",
         "SELECT cs.analysis_unit_id, cs.contrast_id, p.database_name, p.motif_id AS feature_id, p.motif_id AS feature_name FROM contrast_sets cs JOIN presence p ON cs.sequence_id = p.sequence_id",
         "SELECT DISTINCT database_name, motif_id AS feature_id, motif_id AS feature_name FROM motif_rbp_long",
         "a3_a5_ri_rbp_motif_sequence_level_enrichment.tsv"),
        ("rbp_gene",
         "SELECT cs.analysis_unit_id, cs.contrast_id, p.database_name, m.rbp_gene_upper AS feature_id, m.rbp_gene_upper AS feature_name FROM contrast_sets cs JOIN presence p ON cs.sequence_id = p.sequence_id JOIN motif_rbp_long m ON p.motif_id=m.motif_id AND p.database_name=m.database_name",
         "SELECT DISTINCT database_name, rbp_gene_upper AS feature_id, rbp_gene_upper AS feature_name FROM motif_rbp_long",
         "a3_a5_ri_rbp_gene_sequence_level_enrichment.tsv"),
        ("rbp_family",
         "SELECT cs.analysis_unit_id, cs.contrast_id, p.database_name, m.rbp_family AS feature_id, m.rbp_family AS feature_name FROM contrast_sets cs JOIN presence p ON cs.sequence_id = p.sequence_id JOIN motif_rbp_long m ON p.motif_id=m.motif_id AND p.database_name=m.database_name WHERE m.has_family_annotation AND m.rbp_family IS NOT NULL AND m.rbp_family != ''",
         "SELECT DISTINCT database_name, rbp_family AS feature_id, rbp_family AS feature_name FROM motif_rbp_long WHERE has_family_annotation AND rbp_family IS NOT NULL AND rbp_family != ''",
         "a3_a5_ri_rbp_family_sequence_level_enrichment.tsv"),
    ]:
        logger.info("  --- %s ---", feature_level)
        fu = con.execute(fu_sql).df()
        logger.info("  feature_universe: %d rows", len(fu))

        present_counts = con.execute(f"""
            SELECT fh.contrast_id, fh.database_name, '{feature_level}' AS feature_level,
                   fh.feature_id, fh.feature_name, cs.grp,
                   COUNT(DISTINCT cs.analysis_unit_id) AS present_count
            FROM ({feat_sql}) fh
            JOIN contrast_sets cs ON fh.analysis_unit_id = cs.analysis_unit_id AND fh.contrast_id = cs.contrast_id
            GROUP BY fh.contrast_id, fh.database_name, fh.feature_id, fh.feature_name, cs.grp
        """).df()
        logger.info("  present_counts: %d rows", len(present_counts))

        # final_counts
        pos_t = totals[totals["grp"] == "positive"][["contrast_id", "total_count"]].rename(columns={"total_count": "positive_total"})
        bg_t = totals[totals["grp"] == "background"][["contrast_id", "total_count"]].rename(columns={"total_count": "background_total"})

        fc = fu.assign(key=1).merge(pos_t.assign(key=1), on="key", how="inner").drop("key", axis=1)
        fc = fc.merge(bg_t, on="contrast_id", how="inner")

        pos_pc = present_counts[present_counts["grp"] == "positive"][["contrast_id", "database_name", "feature_id", "feature_name", "present_count"]].rename(columns={"present_count": "positive_present"})
        bg_pc = present_counts[present_counts["grp"] == "background"][["contrast_id", "database_name", "feature_id", "feature_name", "present_count"]].rename(columns={"present_count": "background_present"})

        fc = fc.merge(pos_pc, on=["contrast_id", "database_name", "feature_id", "feature_name"], how="left")
        fc = fc.merge(bg_pc, on=["contrast_id", "database_name", "feature_id", "feature_name"], how="left")
        fc["positive_present"] = fc["positive_present"].fillna(0).astype(int)
        fc["background_present"] = fc["background_present"].fillna(0).astype(int)
        fc["positive_absent"] = fc["positive_total"] - fc["positive_present"]
        fc["background_absent"] = fc["background_total"] - fc["background_present"]
        fc["feature_level"] = feature_level
        fc["analysis_unit"] = "event_level_for_A3_A5_positive_and_window_level_background"
        fc["positive_analysis_unit"] = "event_id"
        fc["background_analysis_unit"] = "intron_window_id_or_coordinate_or_sequence_id"
        fc["background_analysis_unit_strategy"] = "coordinate_window_id"
        logger.info("  final_counts: %d rows", len(fc))

        # Fisher
        for i, row in fc.iterrows():
            a, b, c, d = row["positive_present"], row["positive_absent"], row["background_present"], row["background_absent"]
            or_val, p_val = fisher_2x2(a, b, c, d)
            fc.at[i, "odds_ratio_raw"] = round(or_val, 6) if not np.isnan(or_val) else np.nan
            fc.at[i, "p_value_two_sided_fisher"] = p_val if not np.isnan(p_val) else np.nan
            fc.at[i, "log2_or_pseudocount"] = round(log2_or_pseudocount(a, b, c, d), 6)
            fc.at[i, "positive_frequency"] = round(a / row["positive_total"], 6) if row["positive_total"] > 0 else 0
            fc.at[i, "background_frequency"] = round(c / row["background_total"], 6) if row["background_total"] > 0 else 0
        fc["frequency_difference"] = fc["positive_frequency"] - fc["background_frequency"]
        fc["p_value_display"] = fc["p_value_two_sided_fisher"].apply(_display_pval)

        # Zero-count flags
        fc["zero_both_groups"] = (fc["positive_present"] == 0) & (fc["background_present"] == 0)
        fc["log2_or_interpretable"] = ~fc["zero_both_groups"]
        fc["main_plot_candidate"] = False

        # FDR
        fc = apply_fdr(fc, "p_value_two_sided_fisher", "fdr_within_database_contrast",
                       ["database_name", "contrast_id", "feature_level"])
        fc = apply_fdr(fc, "p_value_two_sided_fisher", "fdr_global_same_feature_level",
                       ["database_name", "feature_level"])

        fc["main_plot_candidate"] = (
            (fc["log2_or_pseudocount"] > 0) & (fc["fdr_within_database_contrast"] < 0.05) &
            (fc["log2_or_pseudocount"] >= 0.5) & (fc["positive_present"] >= 10) &
            (~fc["zero_both_groups"]))

        fc.to_csv(outdir / out_fname, sep="\t", index=False)
        logger.info("  -> %s (%d rows, %d candidates)", out_fname, len(fc), fc["main_plot_candidate"].sum())
        all_ext_results.append(fc)

    # ── main_plot_candidates ──
    cols = ["source_file", "contrast_id", "database_name", "feature_level", "feature_id",
            "feature_name", "analysis_unit", "positive_analysis_unit", "background_analysis_unit",
            "background_analysis_unit_strategy",
            "positive_total", "background_total",
            "positive_present", "background_present", "positive_frequency", "background_frequency",
            "odds_ratio_raw", "log2_or_pseudocount", "p_value_two_sided_fisher", "p_value_display",
            "fdr_within_database_contrast", "fdr_global_same_feature_level",
            "main_plot_candidate", "zero_both_groups", "log2_or_interpretable"]
    candidates = []
    for df in all_ext_results:
        sub = df[df["main_plot_candidate"] == True].copy()
        if len(sub) > 0:
            fname_map = {"motif_id": "a3_a5_ri_rbp_motif_sequence_level_enrichment.tsv",
                         "rbp_gene": "a3_a5_ri_rbp_gene_sequence_level_enrichment.tsv",
                         "rbp_family": "a3_a5_ri_rbp_family_sequence_level_enrichment.tsv"}
            sub["source_file"] = sub["feature_level"].map(fname_map)
            candidates.append(sub)
    if candidates:
        merged = pd.concat(candidates, ignore_index=True)
        for c in cols:
            if c not in merged.columns: merged[c] = "" if c == "source_file" else False
        merged[cols].to_csv(outdir / "a3_a5_ri_main_plot_candidates.tsv", sep="\t", index=False)
    else:
        pd.DataFrame(columns=cols).to_csv(outdir / "a3_a5_ri_main_plot_candidates.tsv", sep="\t", index=False)
    n_cand = len(pd.concat(candidates, ignore_index=True)) if candidates else 0
    logger.info("  main_plot_candidates: %d", n_cand)

    # ── README ──
    readme = outdir / "README_event_extension.md"
    readme.write_text(f"""# A3/A5/RI Event Extension — Supplementary Motif Enrichment

This supplementary extension evaluates A3SS, A5SS and RI event classes using existing pre-scanned motif results.

A3SS and A5SS were analyzed by pooling the two competing acceptor- or donor-proximal intronic windows, deduplicated at the event level. An event was considered motif-present if either competing splice-site-proximal window contained the motif.

RI was evaluated at retained intron 5′ and 3′ splice-site-proximal windows. Structurally matched non-retained intron end windows were used as backgrounds.

Fixed 250-bp intronic windows were used, minimizing length-driven motif detection bias. Length/GC-adjusted logistic regression was not performed because these are fixed-length intronic windows.

RESCUE-ESE was not used for these intronic windows; RBP motifs from CISBP-RNA and ATtRACT were used instead.

Zero-count Haldane artifact rows were flagged and excluded from main-plot candidates.

Contrasts: C1-C4 ({len(contrast_avail)} defined, {sum(1 for c in contrast_avail if c['contrast_status']=='PASS')} PASS).
Total main_plot_candidates: {n_cand}.
""")

    con.close()
    logger.info("A3/A5/RI extension complete in %.1fs", time.time() - t0)
    return all_ext_results


def main():
    parser = argparse.ArgumentParser(description="Motif Enrichment — Phase 1 Fisher-only")
    parser.add_argument("--base-dir", type=Path, default=Path("data/motif_analysis"))
    parser.add_argument("--outdir", type=Path, default=Path("data/motif_analysis/05_enrichment"))
    parser.add_argument("--phase", default="phase1")
    parser.add_argument("--fisher-only", action="store_true")
    parser.add_argument("--debug-a1-only", action="store_true")
    parser.add_argument("--add-rescue-density-test", action="store_true")
    parser.add_argument("--add-b1-logistic", action="store_true")
    parser.add_argument("--flag-zero-counts", action="store_true")
    parser.add_argument("--add-a3-a5-ri-extension", action="store_true")
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    metadata = args.base_dir / "02_sequences/metadata/sequence_metadata.tsv"
    presence_path = args.safe_merged_dir if hasattr(args, 'safe_merged_dir') else args.base_dir / "03_fimo_safe/merged/sequence_motif_presence.tsv"
    if not Path(presence_path).exists():
        presence_path = args.base_dir / "03_fimo_safe/merged/sequence_motif_presence.tsv"
    motif_dir = args.base_dir / "01_motifs/processed"

    logger.info("=" * 60)
    logger.info("MOTIF ENRICHMENT — Phase 1 Fisher-only")
    logger.info("debug_a1_only=%s, fisher_only=%s", args.debug_a1_only, args.fisher_only)

    # Load metadata
    meta_full = pd.read_csv(metadata, sep="\t",
                            usecols=["sequence_id", "source_universe", "event_type", "region_type",
                                     "region_class", "gene_id", "actual_length", "gc_content",
                                     "chrom", "strand", "start_0based", "end_0based",
                                     "start_1based", "end_1based"])
    meta_full["actual_length"] = pd.to_numeric(meta_full["actual_length"], errors="coerce")

    rescue_df, density_df, density_summary = None, None, None
    rbp_dfs = []

    # ── Extension-only early return (before SE pipeline) ──
    if args.add_a3_a5_ri_extension:
        # Load motif tables needed for extension
        attract_file_local = "attract_splicing_rbp_motifs.strict_core.tsv"
        attract_path_local = motif_dir / attract_file_local
        if not attract_path_local.exists():
            attract_file_local = "attract_splicing_rbp_motifs.tsv"
            attract_path_local = motif_dir / attract_file_local
        motif_dfs_early = {
            "CISBP-RNA": pd.read_csv(motif_dir / "cisbp_splicing_rbp_motifs.tsv", sep="\t"),
            "ATtRACT": pd.read_csv(attract_path_local, sep="\t"),
        }
        logger.info("Extension-only mode: skipping SE pipeline")
        run_a3_a5_ri_extension(args, presence_path, metadata, motif_dfs_early)
        logger.info("phase1_primary unchanged: TRUE")
        return

    # ── A1: RESCUE-ESE ──
    rescue_df, density_df, density_summary = run_a1(args, meta_full, presence_path, metadata)

    if args.debug_a1_only or args.add_rescue_density_test:
        if rescue_df is not None:
            logger.info("=" * 60)
            logger.info("A1 results:")
            for _, r in rescue_df.iterrows():
                logger.info("  pos_total=%d bg_total=%d pos_present=%d bg_present=%d",
                             r["positive_total"], r["background_total"],
                             r["positive_present"], r["background_present"])
                logger.info("  OR=%.4f log2OR=%.4f p=%.4e FDR=%.4f",
                             r["odds_ratio_raw"], r["log2_or_pseudocount"],
                             r["p_value_two_sided_fisher"], r["fdr_within_database_contrast"])
        run_a1b_density_test(args)
        build_main_plot_candidates(rescue_df, [], args.outdir)
        _update_readme(args)
        if args.debug_a1_only:
            return

    # ── B1/B2/B3 ──
    # Load motif tables
    attract_file = "attract_splicing_rbp_motifs.strict_core.tsv"
    attract_path = motif_dir / attract_file
    if not attract_path.exists():
        attract_file = "attract_splicing_rbp_motifs.tsv"
        attract_path = motif_dir / attract_file
    motif_dfs = {
        "CISBP-RNA": pd.read_csv(motif_dir / "cisbp_splicing_rbp_motifs.tsv", sep="\t"),
        "ATtRACT": pd.read_csv(attract_path, sep="\t"),
    }
    logger.info("Motif DBs: CISBP=%d, ATtRACT=%d (%s)",
                 len(motif_dfs["CISBP-RNA"]), len(motif_dfs["ATtRACT"]), attract_file)

    rbp_dfs = run_rbp_enrichment(args, meta_full, presence_path, motif_dfs, attract_file, metadata)

    # ── Zero-count flagging ──
    if args.flag_zero_counts:
        flag_zero_counts(args)
        # Rebuild main_plot after flagging
        build_main_plot_candidates(rescue_df, rbp_dfs, args.outdir)

    # ── B1 logistic regression ──
    if args.add_b1_logistic:
        run_b1_logistic(args, presence_path, metadata, motif_dfs)

    # ── main_plot_candidates (if not already rebuilt) ──
    if not args.flag_zero_counts:
        build_main_plot_candidates(rescue_df, rbp_dfs, args.outdir)

    _update_readme(args)

    logger.info("=" * 60)
    logger.info("PHASE 1 FISHER-ONLY COMPLETE")
    n_candidates = 0
    for df in (rbp_dfs or []):
        if df is not None and len(df) > 0:
            n_candidates += df["main_plot_candidate"].sum()
    if rescue_df is not None:
        n_candidates += rescue_df["main_plot_candidate"].sum()
    logger.info("Total main_plot_candidates: %d", n_candidates)


if __name__ == "__main__":
    main()
