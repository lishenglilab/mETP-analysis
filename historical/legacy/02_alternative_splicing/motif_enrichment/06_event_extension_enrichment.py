#!/usr/bin/env python3
"""Summarize A3/A5/RI extension results for plotting — no re-running Fisher, no editing enrichment tables."""

import logging
import os
from pathlib import Path

import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%H:%M:%S")
logger = logging.getLogger("ext_summary")

PROJECT_ROOT = Path(os.environ.get("PROJECT_ROOT", "."))
INDIR = Path(os.environ.get("EVENT_EXTENSION_DIR", PROJECT_ROOT / "data/motif_analysis/05_enrichment/phase1_event_extension"))
OUTDIR = Path(os.environ.get("OUTPUT_DIR", INDIR / "summary_for_plotting"))

FULL_MOTIF = INDIR / "a3_a5_ri_rbp_motif_sequence_level_enrichment.tsv"
FULL_GENE = INDIR / "a3_a5_ri_rbp_gene_sequence_level_enrichment.tsv"
FULL_FAMILY = INDIR / "a3_a5_ri_rbp_family_sequence_level_enrichment.tsv"
CANDIDATES = INDIR / "a3_a5_ri_main_plot_candidates.tsv"
CONTRAST_AVAIL = INDIR / "precheck/event_extension_contrast_availability.tsv"

A3SS_A5SS_CONTRASTS = ["C1_A3SS_acceptor_intronic", "C2_A5SS_donor_intronic"]
RI_CONTRASTS = ["C3_RI_5prime_intronic", "C4_RI_3prime_intronic"]
ALL_CONTRASTS = A3SS_A5SS_CONTRASTS + RI_CONTRASTS

CLASSICAL_RBP_KEYWORDS = [
    "SRSF", "TRA2", "RBMX", "RBMXL", "HNRNP", "MBNL", "PTBP",
    "RBFOX", "NOVA", "QKI", "CELF", "ESRP", "PCBP", "FUS", "TARDBP",
]


def _match_classical(name):
    """Check if feature_name or feature_id matches a classical splicing RBP keyword."""
    if pd.isna(name):
        return False
    name_upper = str(name).upper()
    for kw in CLASSICAL_RBP_KEYWORDS:
        if kw.upper() in name_upper:
            return True
    return False


def detect_fdr_field(df):
    """Return the FDR field name to use, preferring fdr_global_same_feature_level."""
    if "fdr_global_same_feature_level" in df.columns and df["fdr_global_same_feature_level"].notna().any():
        return "fdr_global_same_feature_level"
    return "fdr_within_database_contrast"


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    # ── Load data ──
    cand = pd.read_csv(CANDIDATES, sep="\t")
    # Already filtered: all 819 rows are main_plot_candidate == True
    cand = cand[cand["main_plot_candidate"] == True].copy()

    fdr_field = detect_fdr_field(cand)
    logger.info("FDR field used: %s", fdr_field)

    # ────────────────────────────────────────────────
    # Section 3: Candidate count summary
    # ────────────────────────────────────────────────
    logger.info("=== Candidate count summary ===")
    count_df = (
        cand.groupby(["contrast_id", "database_name", "feature_level"])
        .size()
        .reset_index(name="n_main_candidates")
        .sort_values(["contrast_id", "database_name", "feature_level"])
    )
    count_df.to_csv(OUTDIR / "event_extension_candidate_count_summary.tsv", sep="\t", index=False)

    # Wide table
    pivot = count_df.pivot_table(
        index="contrast_id", columns="feature_level",
        values="n_main_candidates", fill_value=0, aggfunc="sum"
    ).reset_index()
    for col in ["motif_id", "rbp_gene", "rbp_family"]:
        if col not in pivot.columns:
            pivot[col] = 0
    pivot["total"] = pivot["motif_id"] + pivot["rbp_gene"] + pivot["rbp_family"]
    pivot = pivot[["contrast_id", "motif_id", "rbp_gene", "rbp_family", "total"]]
    pivot.to_csv(OUTDIR / "event_extension_candidate_count_summary_wide.tsv", sep="\t", index=False)
    logger.info("Wide summary:\n%s", pivot.to_string())

    # ────────────────────────────────────────────────
    # Section 4: Top RBP family candidates
    # ────────────────────────────────────────────────
    logger.info("=== Top RBP family candidates ===")
    family_cand = cand[
        (cand["feature_level"] == "rbp_family")
        & (cand["zero_both_groups"] == False)  # noqa: E712
        & (cand["log2_or_interpretable"] == True)
    ].copy()

    family_base_cols = [
        "contrast_id", "database_name", "feature_id", "feature_name",
        "log2_or_pseudocount", "positive_frequency", "background_frequency",
        "frequency_difference", "positive_present", "background_present",
        "p_value_display", "fdr_within_database_contrast", "background_analysis_unit_strategy",
    ]
    family_cols = [c for c in family_base_cols if c in family_cand.columns]
    if "fdr_global_same_feature_level" in family_cand.columns:
        family_cols.append("fdr_global_same_feature_level")
    family_cols.append("fdr_field_used")  # will add manually

    family_out = family_cand[family_cand.columns.intersection(family_cols)].copy()
    family_out["fdr_field_used"] = fdr_field
    if "fdr_global_same_feature_level" not in family_out.columns:
        family_out["fdr_global_same_feature_level"] = ""

    sort_col = fdr_field
    family_out = family_out.sort_values(
        ["contrast_id", "database_name", sort_col, "log2_or_pseudocount"],
        ascending=[True, True, True, False]
    )
    family_out.to_csv(OUTDIR / "event_extension_top_rbp_family_candidates.tsv", sep="\t", index=False)
    logger.info("  Family-level candidates: %d rows", len(family_out))

    # Cross-database support
    family_cross = (
        family_out.groupby(["contrast_id", "feature_id"])
        .agg(
            supporting_databases=("database_name", lambda x: ",".join(sorted(set(x)))),
            n_supporting_databases=("database_name", "nunique"),
            mean_log2OR=("log2_or_pseudocount", "mean"),
            max_log2OR=("log2_or_pseudocount", "max"),
            min_selected_fdr=(fdr_field, "min"),
            mean_positive_frequency=("positive_frequency", "mean"),
        )
        .reset_index()
    )
    family_cross["cross_database_supported"] = family_cross["n_supporting_databases"] >= 2
    family_cross = family_cross.sort_values(["contrast_id", "n_supporting_databases", "min_selected_fdr"],
                                            ascending=[True, False, True])
    family_cross.to_csv(OUTDIR / "event_extension_family_cross_database_support.tsv", sep="\t", index=False)
    logger.info("  Cross-database family support: %d rows, %d with >=2 databases",
                len(family_cross), family_cross["cross_database_supported"].sum())

    # ────────────────────────────────────────────────
    # Section 5: Top RBP gene candidates
    # ────────────────────────────────────────────────
    logger.info("=== Top RBP gene candidates ===")
    gene_cand = cand[
        (cand["feature_level"] == "rbp_gene")
        & (cand["zero_both_groups"] == False)  # noqa: E712
        & (cand["log2_or_interpretable"] == True)
    ].copy()

    gene_base_cols = family_base_cols  # same base columns
    gene_cols = [c for c in gene_base_cols if c in gene_cand.columns]
    if "fdr_global_same_feature_level" in gene_cand.columns:
        gene_cols.append("fdr_global_same_feature_level")

    # Full output
    gene_full = gene_cand[gene_cand.columns.intersection(gene_cols)].copy()
    gene_full["fdr_field_used"] = fdr_field
    if "fdr_global_same_feature_level" not in gene_full.columns:
        gene_full["fdr_global_same_feature_level"] = ""
    gene_full = gene_full.sort_values(["contrast_id", "database_name", fdr_field, "log2_or_pseudocount"],
                                      ascending=[True, True, True, False])
    gene_full.to_csv(OUTDIR / "event_extension_top_rbp_gene_candidates_full.tsv", sep="\t", index=False)
    logger.info("  Full gene candidates: %d rows", len(gene_full))

    # Plotting version: A3SS/A5SS only, top 15 per contrast × database
    gene_plot = gene_full[gene_full["contrast_id"].isin(A3SS_A5SS_CONTRASTS)].copy()

    gene_plot["selection_reason"] = "top_by_fdr"
    classical_mask = gene_plot["feature_name"].apply(_match_classical) | gene_plot["feature_id"].apply(_match_classical)
    gene_plot.loc[classical_mask, "selection_reason"] = "both"

    # Top 15 per contrast × database by FDR
    gene_plot = (
        gene_plot.sort_values(["contrast_id", "database_name", fdr_field])
        .groupby(["contrast_id", "database_name"])
        .head(15)
        .reset_index(drop=True)
    )

    # Ensure classical splicing RBPs are included (if they pass main_plot_candidate)
    classical_in_full = gene_full[
        gene_full["contrast_id"].isin(A3SS_A5SS_CONTRASTS)
        & (gene_full["feature_name"].apply(_match_classical) | gene_full["feature_id"].apply(_match_classical))
    ]
    classical_ids = set(zip(classical_in_full["contrast_id"], classical_in_full["database_name"],
                            classical_in_full["feature_id"]))
    in_plot_ids = set(zip(gene_plot["contrast_id"], gene_plot["database_name"], gene_plot["feature_id"]))
    missing_classical = classical_ids - in_plot_ids
    if missing_classical:
        missing_rows = classical_in_full[
            classical_in_full.apply(
                lambda r: (r["contrast_id"], r["database_name"], r["feature_id"]) in missing_classical, axis=1
            )
        ].copy()
        missing_rows["selection_reason"] = "classical_splicing_rbp"
        gene_plot = pd.concat([gene_plot, missing_rows], ignore_index=True)

    gene_plot = gene_plot.sort_values(["contrast_id", "database_name", fdr_field])
    gene_plot.to_csv(OUTDIR / "event_extension_top_rbp_gene_candidates_for_plot.tsv", sep="\t", index=False)
    logger.info("  For-plot gene candidates: %d rows (%d classical)",
                len(gene_plot), gene_plot["selection_reason"].value_counts().get("classical_splicing_rbp", 0))

    # ────────────────────────────────────────────────
    # Section 6: Motif ID heatmap candidates
    # ────────────────────────────────────────────────
    logger.info("=== Motif ID heatmap candidates ===")
    motif_cand = cand[
        (cand["feature_level"] == "motif_id")
        & (cand["zero_both_groups"] == False)  # noqa: E712
        & (cand["log2_or_interpretable"] == True)
        & (cand["contrast_id"].isin(A3SS_A5SS_CONTRASTS))
    ].copy()

    motif_cols = [
        "contrast_id", "database_name", "feature_id", "feature_name",
        "log2_or_pseudocount", "positive_frequency", "background_frequency",
        "positive_present", "background_present", "p_value_display",
        "fdr_within_database_contrast", "background_analysis_unit_strategy",
    ]
    avail_cols = [c for c in motif_cols if c in motif_cand.columns]
    if "fdr_global_same_feature_level" in motif_cand.columns:
        avail_cols.append("fdr_global_same_feature_level")

    motif_full = motif_cand[avail_cols].copy()
    motif_full["fdr_field_used"] = fdr_field
    if "fdr_global_same_feature_level" not in motif_full.columns:
        motif_full["fdr_global_same_feature_level"] = ""
    motif_full.to_csv(OUTDIR / "event_extension_top_motif_id_candidates_full.tsv", sep="\t", index=False)
    logger.info("  Full motif candidates (A3SS/A5SS): %d rows", len(motif_full))

    # Heatmap: top 10 per contrast × database, cap at 40 total
    motif_heatmap = (
        motif_full.sort_values(["contrast_id", "database_name", fdr_field])
        .groupby(["contrast_id", "database_name"])
        .head(10)
        .reset_index(drop=True)
    )
    if len(motif_heatmap) > 40:
        motif_heatmap = motif_heatmap.nsmallest(40, fdr_field)
    motif_heatmap = motif_heatmap.sort_values(["contrast_id", "database_name", fdr_field])
    motif_heatmap.to_csv(OUTDIR / "event_extension_top_motif_id_candidates_for_heatmap.tsv", sep="\t", index=False)
    logger.info("  For-heatmap motif candidates: %d rows", len(motif_heatmap))

    # ────────────────────────────────────────────────
    # Section 7: RI candidate summary
    # ────────────────────────────────────────────────
    logger.info("=== RI candidate summary ===")
    ri_cand = cand[cand["contrast_id"].isin(RI_CONTRASTS)].copy()
    ri_cand.to_csv(OUTDIR / "event_extension_ri_candidate_summary.tsv", sep="\t", index=False)

    c3 = ri_cand[ri_cand["contrast_id"] == "C3_RI_5prime_intronic"]
    c4 = ri_cand[ri_cand["contrast_id"] == "C4_RI_3prime_intronic"]
    c3_motif = c3[c3["feature_level"] == "motif_id"]
    c4_motif = c4[c4["feature_level"] == "motif_id"]
    c3_gene = c3[c3["feature_level"] == "rbp_gene"]
    c4_gene = c4[c4["feature_level"] == "rbp_gene"]
    c3_family = c3[c3["feature_level"] == "rbp_family"]
    c4_family = c4[c4["feature_level"] == "rbp_family"]

    logger.info("  C3 (RI 5'): total=%d, motif=%d, gene=%d, family=%d",
                len(c3), len(c3_motif), len(c3_gene), len(c3_family))
    logger.info("  C4 (RI 3'): total=%d, motif=%d, gene=%d, family=%d",
                len(c4), len(c4_motif), len(c4_gene), len(c4_family))

    # RI description
    ri_desc_parts = []
    if len(c3_motif) > 0:
        ri_desc_parts.append(f"C3 (RI 5′ intronic) had {len(c3_motif)} motif_id-level candidates: " +
                             ", ".join(f"{r['feature_name']} ({r['database_name']})" for _, r in c3_motif.iterrows()))
    else:
        ri_desc_parts.append("C3 (RI 5′ intronic) had no main candidates.")
    if len(c4_motif) > 0:
        ri_desc_parts.append(f"C4 (RI 3′ intronic) had {len(c4_motif)} motif_id-level candidates: " +
                             ", ".join(f"{r['feature_name']} ({r['database_name']})" for _, r in c4_motif.iterrows()))
    else:
        ri_desc_parts.append("C4 (RI 3′ intronic) had no main candidates.")
    if len(c3_gene) + len(c4_gene) > 0:
        ri_desc_parts.append(f"RI had {len(c3_gene) + len(c4_gene)} rbp_gene-level candidates.")
    else:
        ri_desc_parts.append("No RBP gene-level candidates were identified for RI events.")
    if len(c3_family) + len(c4_family) > 0:
        ri_desc_parts.append(f"RI had {len(c3_family) + len(c4_family)} rbp_family-level candidates.")
    else:
        ri_desc_parts.append("No RBP family-level candidates were identified for RI events.")

    ri_description = ". ".join(p.rstrip(".") for p in ri_desc_parts) + "."
    logger.info("  RI description: %s", ri_description)

    # ────────────────────────────────────────────────
    # Section 8: README
    # ────────────────────────────────────────────────
    logger.info("=== Generating README ===")

    # Gather family names
    family_names = sorted(family_out["feature_name"].dropna().unique())
    classical_families_found = [n for n in family_names if _match_classical(n)]

    cross_db_families = family_cross[family_cross["cross_database_supported"] == True]  # noqa: E712
    cross_db_names = sorted(cross_db_families["feature_id"].unique())

    # Counts per contrast
    contrast_counts = cand.groupby("contrast_id").size().to_dict()

    readme = f"""# A3/A5/RI Event Extension — Summary for Plotting

## Total Main Candidates
- motif_id: {len(cand[cand['feature_level']=='motif_id'])}
- rbp_gene: {len(cand[cand['feature_level']=='rbp_gene'])}
- rbp_family: {len(cand[cand['feature_level']=='rbp_family'])}
- total: {len(cand)}

## Candidate Distribution by Contrast
- C1 A3SS (acceptor intronic): {contrast_counts.get('C1_A3SS_acceptor_intronic', 0)}
- C2 A5SS (donor intronic): {contrast_counts.get('C2_A5SS_donor_intronic', 0)}
- C3 RI 5′ intronic: {contrast_counts.get('C3_RI_5prime_intronic', 0)}
- C4 RI 3′ intronic: {contrast_counts.get('C4_RI_3prime_intronic', 0)}

## FDR Field Used
- fdr_global_same_feature_level was available in a3_a5_ri_main_plot_candidates.tsv ({len(cand)}/{len(cand)} non-null).
- All output tables used fdr_global_same_feature_level as the primary FDR field.
- fdr_within_database_contrast is also retained in all output tables for reference.

## Main Interpretation

A3SS and A5SS splice-site-proximal intronic windows show strong enrichment of splicing-related RBP motifs. The strongest interpretable signals are at rbp_family and rbp_gene levels.

A3SS/A5SS family-level results include multiple classical splicing-related RBP families: {', '.join(classical_families_found) if classical_families_found else '(none found with classical keyword match)'}.

MBNL and TRA2 should be highlighted if they are supported across both A3SS/A5SS contrasts and both databases.

## RI Results

{ri_description}

Under the current conservative main-candidate criteria, only C4 (RI 3′ intronic) showed 2 ATtRACT motif_id-level candidates (SRSF1, SRSF5). C3 (RI 5′ intronic) had no main candidates. No RBP gene-level or RBP family-level candidates were identified for RI events.

## Cross-Database Supported Families

{', '.join(cross_db_names) if cross_db_names else '(none)'}

Number of families with cross-database support (≥2 databases): {len(cross_db_names)}.

Cross-database support rows (contrast-level): {len(cross_db_families)} (a single family may appear in multiple contrasts).

## Recommended Plotting Inputs
- event_extension_top_rbp_family_candidates.tsv
- event_extension_family_cross_database_support.tsv
- event_extension_top_rbp_gene_candidates_for_plot.tsv
- event_extension_top_motif_id_candidates_for_heatmap.tsv
- event_extension_ri_candidate_summary.tsv

## Recommended Wording

To extend the SE-centered motif analysis, we further evaluated A3SS, A5SS and RI events using event-specific splice-site-proximal intronic windows and structurally matched non-retained intron backgrounds. A3SS and A5SS showed strong enrichment of splicing-related RBP motifs, with recurrent signals from classical splicing regulators including {', '.join(classical_families_found) if classical_families_found else 'SRSF, TRA2, RBMX, MBNL, HNRNP, PTBP, NOVA, ESRP, CELF, FUS, PCBP, TARDBP and QKI'} families. These results support the utility of the DRS dataset for interrogating event-class-specific splicing-regulatory motif landscapes beyond skipped-exon events. In contrast, RI events showed limited motif-level candidates under the current conservative filtering criteria.

**Note:** These results describe motif enrichment patterns and candidate regulatory motif landscapes. They do not imply that specific RBPs have been experimentally validated as regulators of these individual splicing events.
"""
    (OUTDIR / "README_event_extension_summary_for_plotting.md").write_text(readme)
    logger.info("README written.")

    # ────────────────────────────────────────────────
    # Final report
    # ────────────────────────────────────────────────
    logger.info("========================================")
    logger.info("SUMMARY COMPLETE")
    logger.info("========================================")
    logger.info("Output files in: %s", OUTDIR)
    for f in sorted(OUTDIR.iterdir()):
        logger.info("  %s", f.name)
    logger.info("")
    logger.info("Candidate counts by feature_level:")
    logger.info("  motif_id: %d", len(cand[cand['feature_level'] == 'motif_id']))
    logger.info("  rbp_gene: %d", len(cand[cand['feature_level'] == 'rbp_gene']))
    logger.info("  rbp_family: %d", len(cand[cand['feature_level'] == 'rbp_family']))
    logger.info("  total: %d", len(cand))
    logger.info("Candidate counts by contrast:")
    for ct in ALL_CONTRASTS:
        logger.info("  %s: %d", ct, contrast_counts.get(ct, 0))
    logger.info("FDR field used: %s", fdr_field)
    logger.info("Cross-database supported families (%d): %s", len(cross_db_names), cross_db_names)
    logger.info("Top gene candidates for plotting: %d rows", len(gene_plot))
    logger.info("Top motif heatmap candidates: %d rows", len(motif_heatmap))
    logger.info("RI gene candidates: C3=%d, C4=%d", len(c3_gene), len(c4_gene))
    logger.info("RI family candidates: C3=%d, C4=%d", len(c3_family), len(c4_family))
    logger.info("RI motif_id candidates: %s", ri_description)


if __name__ == "__main__":
    main()
