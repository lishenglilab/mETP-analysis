"""Historical supplementary-table generator.

The corrected R2 Table S3 route is ``m5/compute_s3.py``. This generator is
kept for source history and is not a default release command.

See docs/historical-recipes.md for the scratch layout. The table directory must be new."""

from __future__ import annotations

import math
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable
from xml.sax.saxutils import escape

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


BASE = Path(".")
MOUSE_DIR = BASE / "data/motif_analysis/05_enrichment_mouse_only"
OUTDIR = BASE / "table"

INPUT_SPECS = [
    (
        "SE",
        MOUSE_DIR / "03_enrichment_SE/rbp_motif_sequence_level_enrichment.tsv",
    ),
    (
        "A3_A5_RI",
        MOUSE_DIR
        / "04_enrichment_A3_A5_RI/a3_a5_ri_rbp_motif_sequence_level_enrichment.tsv",
    ),
    (
        "MXE_AFE_ALE_Phase4D",
        MOUSE_DIR
        / "05_enrichment_MXE_AFE_ALE/phase4D_mouse_only_enrichment_results/fisher/phase4D_fimo_motif_id_fisher_candidate_level.tsv.gz",
    ),
]
WHITELIST_PATH = (
    MOUSE_DIR / "01_mouse_motif_whitelist/mouse_specific_motif_whitelist.tsv"
)

CONTRAST_MAP = {
    "B1": (
        "SE",
        "SE exon body",
        "SE alternative exon body",
        "Constitutive exon body background",
    ),
    "B2": (
        "SE",
        "SE upstream intron",
        "SE upstream flanking intronic window",
        "Non-retained intron 3' end background",
    ),
    "B3": (
        "SE",
        "SE downstream intron",
        "SE downstream flanking intronic window",
        "Non-retained intron 5' end background",
    ),
    "C1_A3SS_acceptor_intronic": (
        "A3SS",
        "A3SS acceptor intron",
        "A3SS paired competing acceptor-proximal intronic windows, event-level collapsed",
        "Matched non-retained intron acceptor-side background",
    ),
    "C2_A5SS_donor_intronic": (
        "A5SS",
        "A5SS donor intron",
        "A5SS paired competing donor-proximal intronic windows, event-level collapsed",
        "Matched non-retained intron donor-side background",
    ),
    "C3_RI_5prime_intronic": (
        "RI",
        "RI 5' intron",
        "Retained intron 5' end intronic window",
        "Non-retained intron 5' end background",
    ),
    "C4_RI_3prime_intronic": (
        "RI",
        "RI 3' intron",
        "Retained intron 3' end intronic window",
        "Non-retained intron 3' end background",
    ),
    "D1_MXE_exon_body": (
        "MXE",
        "MXE exon body",
        "Mutually exclusive exon body windows",
        "Matched exon-body background",
    ),
    "D2_MXE_acceptor_intronic": (
        "MXE",
        "MXE acceptor intron",
        "MXE acceptor-proximal intronic windows",
        "Matched acceptor-proximal intronic background",
    ),
    "D3_MXE_donor_intronic": (
        "MXE",
        "MXE donor intron",
        "MXE donor-proximal intronic windows",
        "Matched donor-proximal intronic background",
    ),
    "D4_AFE_exon_body": (
        "AFE",
        "AFE exon body",
        "Alternative first exon body windows",
        "Matched exon-body background",
    ),
    "D5_AFE_donor_intronic": (
        "AFE",
        "AFE donor intron",
        "Alternative first exon donor-proximal intronic windows",
        "Matched donor-proximal intronic background",
    ),
    "D6_ALE_exon_body": (
        "ALE",
        "ALE exon body",
        "Alternative last exon body windows",
        "Matched exon-body background",
    ),
    "D7_ALE_acceptor_intronic": (
        "ALE",
        "ALE acceptor intron",
        "Alternative last exon acceptor-proximal intronic windows",
        "Matched acceptor-proximal intronic background",
    ),
}

P_VALUE_CANDIDATES = [
    "p_value_fisher",
    "fisher_p_value",
    "fisher_p",
    "fisher_pval",
    "p_value_two_sided",
    "p_value_two_sided_fisher",
    "p_value_raw",
    "p_value",
    "pvalue",
    "pval",
    "p",
]
OR_CANDIDATES = [
    "odds_ratio_fisher",
    "fisher_odds_ratio",
    "fisher_or",
    "or_fisher",
    "odds_ratio_raw",
    "odds_ratio",
    "oddsratio",
    "or",
]

STANDARD_COLUMNS = [
    "source_module",
    "event_type",
    "contrast_id_raw",
    "contrast_id",
    "contrast_label",
    "positive_region_definition",
    "background_region_definition",
    "database_name",
    "feature_level",
    "motif_id",
    "motif_name",
    "rbp_gene_original",
    "rbp_gene_upper",
    "rbp_family_or_domain",
    "species_raw",
    "species_category",
    "keep_reason",
    "positive_total",
    "background_total",
    "positive_present",
    "background_present",
    "positive_frequency",
    "background_frequency",
    "odds_ratio_fisher",
    "odds_ratio_source",
    "log2_or_pseudocount",
    "log2_or_for_reporting",
    "effect_size_note",
    "enrichment_direction",
    "p_value_fisher",
    "p_value_source",
    "p_value_display",
    "fdr_within_database_contrast",
    "fdr_within_database_contrast_display",
    "fdr_global_same_feature_level",
    "fdr_global_same_feature_level_display",
    "main_plot_candidate",
    "zero_both_groups",
    "log2_or_interpretable",
    "tested_motif_is_mouse_specific",
    "supplementary_table_notes",
    "source_file",
]


def first_existing(df: pd.DataFrame, candidates: Iterable[str]) -> str | None:
    for col in candidates:
        if col in df.columns:
            return col
    return None


def numeric_series(df: pd.DataFrame, col: str | None) -> pd.Series:
    if col is None or col not in df.columns:
        return pd.Series(np.nan, index=df.index, dtype="float64")
    return pd.to_numeric(df[col], errors="coerce")


def text_series(df: pd.DataFrame, col: str | None) -> pd.Series:
    if col is None or col not in df.columns:
        return pd.Series(pd.NA, index=df.index, dtype="string")
    return df[col].astype("string")


def bool_series(df: pd.DataFrame, col: str | None, default: bool | None = None) -> pd.Series:
    if col is None or col not in df.columns:
        return pd.Series(default, index=df.index, dtype="boolean")
    raw = df[col]
    if pd.api.types.is_bool_dtype(raw):
        return raw.astype("boolean")
    return (
        raw.astype("string")
        .str.strip()
        .str.lower()
        .map({"true": True, "false": False, "1": True, "0": False, "yes": True, "no": False})
        .astype("boolean")
    )


def format_p_display_value(x: object) -> str | pd.NA:
    if pd.isna(x):
        return pd.NA
    x = float(x)
    if x == 0 or x < 2.2e-16:
        return "<2.2e-16"
    return f"{x:.3e}"


def bh_adjust(values: pd.Series) -> pd.Series:
    p = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    out = np.full(len(p), np.nan, dtype=float)
    mask = ~np.isnan(p)
    if not mask.any():
        return pd.Series(out, index=values.index)
    idx = np.where(mask)[0]
    order = np.argsort(p[mask])
    sorted_idx = idx[order]
    sorted_p = p[sorted_idx]
    n = len(sorted_p)
    ranks = np.arange(1, n + 1, dtype=float)
    adjusted = sorted_p * n / ranks
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1.0)
    out[sorted_idx] = adjusted
    return pd.Series(out, index=values.index)


def fisher_from_counts(row: pd.Series) -> tuple[float, float, str, str]:
    counts = [
        row["positive_present"],
        row["positive_total"] - row["positive_present"],
        row["background_present"],
        row["background_total"] - row["background_present"],
    ]
    if any(pd.isna(x) for x in counts) or any(float(x) < 0 for x in counts):
        return (np.nan, np.nan, "unavailable_counts", "unavailable_counts")
    table = [[counts[0], counts[1]], [counts[2], counts[3]]]
    odds_ratio, p_value = fisher_exact(table, alternative="two-sided")
    or_source = "recomputed_from_2x2_counts"
    if not np.isfinite(odds_ratio):
        odds_ratio = ((counts[0] + 0.5) * (counts[3] + 0.5)) / (
            (counts[1] + 0.5) * (counts[2] + 0.5)
        )
        or_source = "haldane_pseudocount_for_undefined_fisher_or"
    return (float(odds_ratio), float(p_value), or_source, "recomputed_from_2x2_counts")


def standardize_contrast(module: str, contrast: pd.Series) -> pd.Series:
    clean = contrast.astype("string")
    if module == "SE":
        clean = clean.str.replace(r"_(ATTRACT|ATtRACT|CISBP)$", "", regex=True)
    return clean


def read_and_standardize(path: Path, module: str) -> pd.DataFrame:
    raw = pd.read_csv(path, sep="\t", low_memory=False)
    orig = raw.copy()
    orig.columns = [f"orig_{c}" for c in orig.columns]
    orig = orig.loc[:, [c for c in orig.columns if "heatmap" not in c.lower()]]

    df = pd.DataFrame(index=raw.index)
    df["source_module"] = module
    df["source_file"] = str(path)
    df["database_name"] = text_series(raw, first_existing(raw, ["database_name", "database"]))
    df["feature_level"] = text_series(raw, "feature_level").fillna("motif_id")
    df["motif_id"] = text_series(raw, first_existing(raw, ["motif_id", "feature_id"]))
    df["motif_name"] = text_series(raw, first_existing(raw, ["motif_name", "feature_name"]))
    df["contrast_id_raw"] = text_series(raw, "contrast_id")
    df["contrast_id"] = standardize_contrast(module, df["contrast_id_raw"])

    contrast_meta = df["contrast_id"].map(CONTRAST_MAP)
    df["event_type"] = contrast_meta.map(lambda x: x[0] if isinstance(x, tuple) else pd.NA)
    df["contrast_label"] = contrast_meta.map(lambda x: x[1] if isinstance(x, tuple) else pd.NA)
    df["positive_region_definition"] = contrast_meta.map(
        lambda x: x[2] if isinstance(x, tuple) else pd.NA
    )
    df["background_region_definition"] = contrast_meta.map(
        lambda x: x[3] if isinstance(x, tuple) else pd.NA
    )

    for col in [
        "positive_total",
        "background_total",
        "positive_present",
        "background_present",
        "positive_absent",
        "background_absent",
    ]:
        df[col] = numeric_series(raw, col)
    df["positive_absent"] = df["positive_absent"].fillna(
        df["positive_total"] - df["positive_present"]
    )
    df["background_absent"] = df["background_absent"].fillna(
        df["background_total"] - df["background_present"]
    )

    df["positive_frequency"] = numeric_series(raw, "positive_frequency")
    df["background_frequency"] = numeric_series(raw, "background_frequency")
    positive_frequency_from_counts = pd.Series(
        np.where(
            df["positive_total"] > 0,
            df["positive_present"] / df["positive_total"],
            np.nan,
        ),
        index=df.index,
    )
    background_frequency_from_counts = pd.Series(
        np.where(
            df["background_total"] > 0,
            df["background_present"] / df["background_total"],
            np.nan,
        ),
        index=df.index,
    )
    df["positive_frequency"] = df["positive_frequency"].fillna(
        positive_frequency_from_counts
    )
    df["background_frequency"] = df["background_frequency"].fillna(
        background_frequency_from_counts
    )

    or_col = first_existing(raw, OR_CANDIDATES)
    p_col = first_existing(raw, P_VALUE_CANDIDATES)
    df["odds_ratio_fisher"] = numeric_series(raw, or_col)
    df["p_value_fisher"] = numeric_series(raw, p_col)
    df["odds_ratio_source"] = np.where(df["odds_ratio_fisher"].notna(), "source_table", pd.NA)
    df["p_value_source"] = np.where(df["p_value_fisher"].notna(), "source_table", pd.NA)

    missing_stat = df["odds_ratio_fisher"].isna() | df["p_value_fisher"].isna()
    if missing_stat.any():
        recomputed = df.loc[missing_stat].apply(fisher_from_counts, axis=1, result_type="expand")
        recomputed.columns = [
            "odds_ratio_fisher_recomputed",
            "p_value_fisher_recomputed",
            "odds_ratio_source_recomputed",
            "p_value_source_recomputed",
        ]
        target = recomputed.index
        df.loc[target, "odds_ratio_fisher"] = df.loc[target, "odds_ratio_fisher"].fillna(
            recomputed["odds_ratio_fisher_recomputed"]
        )
        df.loc[target, "p_value_fisher"] = df.loc[target, "p_value_fisher"].fillna(
            recomputed["p_value_fisher_recomputed"]
        )
        df.loc[target, "odds_ratio_source"] = df.loc[target, "odds_ratio_source"].fillna(
            recomputed["odds_ratio_source_recomputed"]
        )
        df.loc[target, "p_value_source"] = df.loc[target, "p_value_source"].fillna(
            recomputed["p_value_source_recomputed"]
        )

    df["log2_or_pseudocount"] = numeric_series(raw, "log2_or_pseudocount")
    haldane_or = ((df["positive_present"] + 0.5) * (df["background_absent"] + 0.5)) / (
        (df["positive_absent"] + 0.5) * (df["background_present"] + 0.5)
    )
    df["log2_or_pseudocount"] = df["log2_or_pseudocount"].fillna(np.log2(haldane_or))

    zero_from_source = bool_series(raw, "zero_both_groups")
    df["zero_both_groups"] = zero_from_source.fillna(
        (df["positive_present"] == 0) & (df["background_present"] == 0)
    )
    df["log2_or_interpretable"] = (~df["zero_both_groups"].astype(bool)).astype(bool)
    df["log2_or_for_reporting"] = df["log2_or_pseudocount"].where(
        df["log2_or_interpretable"], np.nan
    )
    df["effect_size_note"] = np.where(
        df["zero_both_groups"].astype(bool),
        "zero in both groups; pseudocount log2OR is not interpretable",
        "interpretable",
    )
    df["enrichment_direction"] = np.select(
        [
            df["log2_or_for_reporting"].isna(),
            df["log2_or_for_reporting"] > 0,
            df["log2_or_for_reporting"] < 0,
        ],
        ["not_interpretable", "enriched", "depleted"],
        default="no_difference",
    )

    df["fdr_within_database_contrast"] = numeric_series(
        raw, "fdr_within_database_contrast"
    )
    df["fdr_global_same_feature_level"] = numeric_series(
        raw, "fdr_global_same_feature_level"
    )
    df["main_plot_candidate"] = bool_series(raw, "main_plot_candidate")
    candidate_recomputed = df["main_plot_candidate"].isna()
    df.loc[candidate_recomputed, "main_plot_candidate"] = (
        (df.loc[candidate_recomputed, "fdr_within_database_contrast"] < 0.05)
        & (df.loc[candidate_recomputed, "log2_or_for_reporting"] >= 0.5)
        & (df.loc[candidate_recomputed, "positive_present"] >= 10)
        & (~df.loc[candidate_recomputed, "zero_both_groups"].astype(bool))
        & (df.loc[candidate_recomputed, "log2_or_interpretable"].astype(bool))
    )
    df["main_plot_candidate"] = df["main_plot_candidate"].astype(bool)
    df["main_plot_candidate_source"] = np.where(
        candidate_recomputed, "recomputed_common_threshold", "source_table"
    )

    df["p_value_display"] = df["p_value_fisher"].map(format_p_display_value)
    notes = pd.Series("", index=df.index, dtype="string")
    if module == "MXE_AFE_ALE_Phase4D":
        notes.loc[:] = "For the MXE/AFE/ALE module, motif-level tests reflect the mouse-specific motifs evaluable in the Phase4D event-window analysis."
    notes = notes.mask(
        df["main_plot_candidate_source"].eq("recomputed_common_threshold"),
        (notes.fillna("") + " main_plot_candidate recomputed using common supplementary-table thresholds.").str.strip(),
    )
    notes = notes.mask(
        df["odds_ratio_source"].eq("haldane_pseudocount_for_undefined_fisher_or"),
        (
            notes.fillna("")
            + " Undefined Fisher odds ratio was reported using Haldane pseudocount OR for non-missing QC."
        ).str.strip(),
    )
    df["supplementary_table_notes"] = notes.replace("", pd.NA)

    return pd.concat([df, orig], axis=1)


def fill_fdrs(df: pd.DataFrame) -> pd.DataFrame:
    within = df.groupby(["database_name", "contrast_id", "feature_level"], dropna=False)[
        "p_value_fisher"
    ].transform(bh_adjust)
    global_fdr = df.groupby(["database_name", "feature_level"], dropna=False)[
        "p_value_fisher"
    ].transform(bh_adjust)
    df["fdr_within_database_contrast"] = df["fdr_within_database_contrast"].fillna(within)
    df["fdr_global_same_feature_level"] = df["fdr_global_same_feature_level"].fillna(global_fdr)
    df["fdr_within_database_contrast_display"] = df[
        "fdr_within_database_contrast"
    ].map(format_p_display_value)
    df["fdr_global_same_feature_level_display"] = df[
        "fdr_global_same_feature_level"
    ].map(format_p_display_value)
    return df


def build_whitelist() -> pd.DataFrame:
    wl = pd.read_csv(WHITELIST_PATH, sep="\t", low_memory=False)
    wl = wl.rename(
        columns={
            "database": "database_name",
            "motif_name": "motif_name_whitelist",
            "rbp_family": "rbp_family_or_domain",
        }
    )
    keep = [
        "database_name",
        "motif_id",
        "motif_name_whitelist",
        "rbp_gene_original",
        "rbp_gene_upper",
        "rbp_family_or_domain",
        "species_raw",
        "species_category",
        "keep_reason",
    ]
    return wl[keep].drop_duplicates(["database_name", "motif_id"])


def finalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    df["motif_name"] = df["motif_name"].fillna(df["motif_name_whitelist"])
    df = df.drop(columns=["motif_name_whitelist"])
    df["tested_motif_is_mouse_specific"] = df["species_category"].eq("mouse")
    for col in STANDARD_COLUMNS:
        if col not in df.columns:
            df[col] = pd.NA
    orig_cols = sorted(
        c
        for c in df.columns
        if c.startswith("orig_") and "heatmap" not in c.lower()
    )
    return df[STANDARD_COLUMNS + orig_cols]


def build_summary(df: pd.DataFrame) -> pd.DataFrame:
    summary = (
        df.groupby(
            [
                "source_module",
                "event_type",
                "contrast_id",
                "contrast_label",
                "positive_region_definition",
                "background_region_definition",
                "database_name",
            ],
            dropna=False,
        )
        .agg(
            n_tests=("motif_id", "size"),
            n_unique_motif_id=("motif_id", "nunique"),
            n_main_plot_candidates=("main_plot_candidate", "sum"),
            n_zero_both_groups=("zero_both_groups", "sum"),
            n_log2_or_interpretable=("log2_or_interpretable", "sum"),
            min_p_value_fisher=("p_value_fisher", "min"),
            min_fdr_within_database_contrast=("fdr_within_database_contrast", "min"),
            max_log2_or_for_reporting=("log2_or_for_reporting", "max"),
            min_log2_or_for_reporting=("log2_or_for_reporting", "min"),
        )
        .reset_index()
    )
    return summary.sort_values(["event_type", "contrast_id", "database_name"])


def build_qc(df: pd.DataFrame, duplicate_qc: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    main = pd.DataFrame(
        [
            {
                "n_input_motif_enrichment_files": len(INPUT_SPECS),
                "n_rows_full_motif_table": len(df),
                "n_unique_motif_id": df["motif_id"].nunique(dropna=True),
                "n_unique_event_type": df["event_type"].nunique(dropna=True),
                "n_unique_contrast_id": df["contrast_id"].nunique(dropna=True),
                "n_unique_database": df["database_name"].nunique(dropna=True),
                "n_mouse_specific_rows": int(df["tested_motif_is_mouse_specific"].sum()),
                "n_non_mouse_or_unmatched_rows": int(
                    (~df["tested_motif_is_mouse_specific"]).sum()
                ),
                "n_main_plot_candidates": int(df["main_plot_candidate"].sum()),
                "n_duplicate_motif_tests": len(duplicate_qc),
                "n_positive_region_definition_NA": int(
                    df["positive_region_definition"].isna().sum()
                ),
                "n_background_region_definition_NA": int(
                    df["background_region_definition"].isna().sum()
                ),
            }
        ]
    )
    stat = pd.DataFrame(
        [
            {
                "n_rows": len(df),
                "n_odds_ratio_fisher_NA": int(df["odds_ratio_fisher"].isna().sum()),
                "n_p_value_fisher_NA": int(df["p_value_fisher"].isna().sum()),
                "n_positive_total_NA": int(df["positive_total"].isna().sum()),
                "n_background_total_NA": int(df["background_total"].isna().sum()),
                "n_positive_present_NA": int(df["positive_present"].isna().sum()),
                "n_background_present_NA": int(df["background_present"].isna().sum()),
                "n_log2_or_pseudocount_NA": int(df["log2_or_pseudocount"].isna().sum()),
                "n_log2_or_for_reporting_NA": int(
                    df["log2_or_for_reporting"].isna().sum()
                ),
                "n_zero_both_groups_TRUE": int(df["zero_both_groups"].sum()),
                "n_log2_or_interpretable_FALSE": int(
                    (~df["log2_or_interpretable"].astype(bool)).sum()
                ),
                "n_p_value_fisher_zero": int((df["p_value_fisher"] == 0).sum()),
                "n_fdr_within_database_contrast_zero": int(
                    (df["fdr_within_database_contrast"] == 0).sum()
                ),
                "n_fdr_global_same_feature_level_zero": int(
                    (df["fdr_global_same_feature_level"] == 0).sum()
                ),
            }
        ]
    )
    return main, stat


def build_data_dictionary() -> pd.DataFrame:
    descriptions = {
        "source_module": "Source enrichment module.",
        "event_type": "Standard AS event type.",
        "contrast_id_raw": "Original contrast identifier in the source table.",
        "contrast_id": "Standardized contrast identifier.",
        "contrast_label": "Short human-readable contrast label.",
        "positive_region_definition": "Positive motif-search region tested.",
        "background_region_definition": "Background motif-search region.",
        "database_name": "Motif database.",
        "feature_level": "Feature level; expected motif_id for this table.",
        "motif_id": "Mouse-specific motif identifier.",
        "motif_name": "Motif name from source or whitelist.",
        "rbp_gene_original": "RBP gene label from mouse motif whitelist.",
        "rbp_gene_upper": "Uppercase RBP gene label from whitelist.",
        "rbp_family_or_domain": "RBP family/domain from whitelist.",
        "species_raw": "Raw species label from whitelist.",
        "species_category": "Whitelist species category.",
        "keep_reason": "Reason motif was retained in mouse whitelist.",
        "positive_total": "Number of positive analysis units.",
        "background_total": "Number of background analysis units.",
        "positive_present": "Positive units with motif present.",
        "background_present": "Background units with motif present.",
        "positive_frequency": "positive_present / positive_total.",
        "background_frequency": "background_present / background_total.",
        "odds_ratio_fisher": "Fisher odds ratio where defined; Haldane OR only used for undefined zero cases.",
        "odds_ratio_source": "Whether OR came from source table or was recomputed.",
        "log2_or_pseudocount": "Pseudocount log2 odds ratio.",
        "log2_or_for_reporting": "Reporting effect size; NA for zero-both rows.",
        "effect_size_note": "Interpretability note for effect size.",
        "enrichment_direction": "Direction based on log2_or_for_reporting.",
        "p_value_fisher": "Two-sided Fisher p-value.",
        "p_value_source": "Whether p-value came from source table or recomputation.",
        "p_value_display": "Formatted p-value display string.",
        "fdr_within_database_contrast": "BH FDR within database x contrast x feature level.",
        "fdr_within_database_contrast_display": "Formatted within-contrast FDR.",
        "fdr_global_same_feature_level": "BH FDR within database x feature level.",
        "fdr_global_same_feature_level_display": "Formatted global FDR.",
        "main_plot_candidate": "Candidate flag from source or common threshold when missing.",
        "zero_both_groups": "TRUE when motif is absent in both positive and background groups.",
        "log2_or_interpretable": "FALSE for zero-both rows.",
        "tested_motif_is_mouse_specific": "TRUE when whitelist confirms species_category == mouse.",
        "supplementary_table_notes": "Row-level notes for Phase4D universe or recomputed fields.",
        "source_file": "Full source table path.",
    }
    return pd.DataFrame(
        [{"field": field, "description": descriptions.get(field, "Original source column.")}
         for field in STANDARD_COLUMNS]
    )


def excel_col(n: int) -> str:
    letters = ""
    while n:
        n, rem = divmod(n - 1, 26)
        letters = chr(65 + rem) + letters
    return letters


def cell_xml(value: object, row: int, col: int) -> str:
    if pd.isna(value):
        return ""
    ref = f"{excel_col(col)}{row}"
    if isinstance(value, (bool, np.bool_)):
        return f'<c r="{ref}" t="b"><v>{1 if value else 0}</v></c>'
    if isinstance(value, (int, float, np.integer, np.floating)) and math.isfinite(float(value)):
        return f'<c r="{ref}"><v>{value}</v></c>'
    text = escape(str(value))
    return f'<c r="{ref}" t="inlineStr"><is><t>{text}</t></is></c>'


def worksheet_xml(df: pd.DataFrame) -> str:
    rows = []
    header_cells = [cell_xml(col, 1, i + 1) for i, col in enumerate(df.columns)]
    rows.append(f'<row r="1">{"".join(header_cells)}</row>')
    for ridx, row in enumerate(df.itertuples(index=False, name=None), start=2):
        cells = [cell_xml(value, ridx, cidx + 1) for cidx, value in enumerate(row)]
        rows.append(f'<row r="{ridx}">{"".join(cells)}</row>')
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(rows)}</sheetData>'
        "</worksheet>"
    )


def write_minimal_xlsx(path: Path, sheets: dict[str, pd.DataFrame]) -> None:
    sheet_items = list(sheets.items())
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        overrides = [
            '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
            '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>',
            '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>',
            '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>',
        ]
        for i in range(1, len(sheet_items) + 1):
            overrides.append(
                f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            )
        zf.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            f'{"".join(overrides)}</Types>',
        )
        zf.writestr(
            "_rels/.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
            '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>'
            '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/>'
            "</Relationships>",
        )
        sheets_xml = "".join(
            f'<sheet name="{escape(name[:31])}" sheetId="{i}" r:id="rId{i}"/>'
            for i, (name, _) in enumerate(sheet_items, start=1)
        )
        zf.writestr(
            "xl/workbook.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            f"<sheets>{sheets_xml}</sheets></workbook>",
        )
        rels_xml = "".join(
            f'<Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i}.xml"/>'
            for i in range(1, len(sheet_items) + 1)
        )
        zf.writestr(
            "xl/_rels/workbook.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            f"{rels_xml}"
            f'<Relationship Id="rId{len(sheet_items)+1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "xl/styles.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<fonts count="1"><font><sz val="11"/><name val="Calibri"/></font></fonts>'
            '<fills count="1"><fill><patternFill patternType="none"/></fill></fills>'
            '<borders count="1"><border/></borders>'
            '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
            '<cellXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/></cellXfs>'
            "</styleSheet>",
        )
        now = datetime.now(timezone.utc).isoformat()
        zf.writestr(
            "docProps/core.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
            'xmlns:dc="http://purl.org/dc/elements/1.1/" '
            'xmlns:dcterms="http://purl.org/dc/terms/" '
            'xmlns:dcmitype="http://purl.org/dc/dcmitype/" '
            'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
            "<dc:title>Supplementary Table Sx mouse-specific motif-level results</dc:title>"
            f'<dcterms:created xsi:type="dcterms:W3CDTF">{now}</dcterms:created>'
            f'<dcterms:modified xsi:type="dcterms:W3CDTF">{now}</dcterms:modified>'
            "</cp:coreProperties>",
        )
        zf.writestr(
            "docProps/app.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties">'
            "<Application>Codex generated OOXML</Application>"
            "</Properties>",
        )
        for i, (_, df) in enumerate(sheet_items, start=1):
            zf.writestr(f"xl/worksheets/sheet{i}.xml", worksheet_xml(df))


def build_readme(qc: pd.DataFrame, stat_qc: pd.DataFrame, xlsx_generated: bool) -> str:
    q = qc.iloc[0].to_dict()
    s = stat_qc.iloc[0].to_dict()
    warnings = []
    if q["n_non_mouse_or_unmatched_rows"] != 0:
        warnings.append("WARNING: non-mouse or whitelist-unmatched rows were detected.")
    if q["n_duplicate_motif_tests"] != 0:
        warnings.append("WARNING: duplicate motif tests were detected; see duplicate_motif_test_qc.tsv.")
    if q["n_positive_region_definition_NA"] != 0 or q["n_background_region_definition_NA"] != 0:
        warnings.append("WARNING: missing region definitions were detected.")
    if s["n_odds_ratio_fisher_NA"] != 0 or s["n_p_value_fisher_NA"] != 0:
        warnings.append("WARNING: missing Fisher OR or p-values were detected.")
    if not warnings:
        warnings.append("All required hard QC checks passed.")
    xlsx_note = (
        "Excel workbook generated using a minimal OOXML writer implemented in Python stdlib."
        if xlsx_generated
        else "Excel workbook not generated."
    )
    return "\n".join(
        [
            "# Supplementary Table Sx",
            "",
            "This directory contains the revised mouse-specific full motif_id-level enrichment table.",
            "",
            "The table is based only on mouse-only motif enrichment results under:",
            f"`{MOUSE_DIR}`",
            "",
            "Non-mouse motifs were excluded before enrichment by the mouse-specific motif whitelist. The final table joins each tested motif to the whitelist and checks `species_category == \"mouse\"`.",
            "",
            "Included AS event types: SE, A3SS, A5SS, RI, MXE, AFE, and ALE.",
            "",
            "SE `contrast_id` values were standardized from database-suffixed values such as `B1_ATTRACT` and `B1_CISBP` to `B1`; the original identifier is retained in `contrast_id_raw`.",
            "",
            "For the MXE/AFE/ALE module, motif-level tests reflect the mouse-specific motifs evaluable in the Phase4D event-window analysis.",
            "",
            "Zero-both rows keep `log2_or_pseudocount`, but `log2_or_for_reporting` is set to NA because the pseudocount effect size is not interpretable.",
            "",
            "Display columns use `<2.2e-16` for floating point underflow or extremely small p/FDR values while preserving numeric fields.",
            "",
            "This table supports the manuscript statement: \"the full mouse-specific motif-level enrichment results are provided in revised Supplementary Table Sx.\"",
            "",
            "## QC summary",
            "",
            f"- n_rows_full_motif_table: {q['n_rows_full_motif_table']}",
            f"- n_unique_event_type: {q['n_unique_event_type']}",
            f"- n_unique_contrast_id: {q['n_unique_contrast_id']}",
            f"- n_unique_database: {q['n_unique_database']}",
            f"- n_non_mouse_or_unmatched_rows: {q['n_non_mouse_or_unmatched_rows']}",
            f"- n_duplicate_motif_tests: {q['n_duplicate_motif_tests']}",
            f"- n_odds_ratio_fisher_NA: {s['n_odds_ratio_fisher_NA']}",
            f"- n_p_value_fisher_NA: {s['n_p_value_fisher_NA']}",
            f"- n_positive_region_definition_NA: {q['n_positive_region_definition_NA']}",
            f"- n_background_region_definition_NA: {q['n_background_region_definition_NA']}",
            "",
            "## QC status",
            "",
            *[f"- {w}" for w in warnings],
            "",
            "## Excel workbook",
            "",
            xlsx_note,
            "",
            "## Files",
            "",
            "- combined_mouse_only_full_motif_id_level_enrichment.tsv",
            "- combined_mouse_only_full_motif_id_level_enrichment.tsv.gz",
            "- Supplementary_Table_Sx_mouse_specific_motif_level_results.xlsx",
            "- combined_mouse_only_full_motif_id_level_enrichment.qc.tsv",
            "- motif_level_stat_field_qc.tsv",
            "- duplicate_motif_test_qc.tsv",
            "- summary_by_contrast.tsv",
        ]
    )


def main() -> None:
    for _, path in INPUT_SPECS:
        if not path.exists():
            raise FileNotFoundError(path)
    if not WHITELIST_PATH.exists():
        raise FileNotFoundError(WHITELIST_PATH)
    OUTDIR.mkdir(mode=0o700, exist_ok=False)

    parts = [read_and_standardize(path, module) for module, path in INPUT_SPECS]
    combined = pd.concat(parts, ignore_index=True, sort=False)
    combined = fill_fdrs(combined)
    whitelist = build_whitelist()
    combined = combined.merge(
        whitelist, on=["database_name", "motif_id"], how="left", validate="many_to_one"
    )
    final = finalize_columns(combined)

    duplicates = (
        final.groupby(["source_module", "database_name", "contrast_id", "motif_id"], dropna=False)
        .size()
        .reset_index(name="n")
        .query("n > 1")
        .sort_values(["source_module", "database_name", "contrast_id", "motif_id"])
    )
    summary = build_summary(final)
    qc, stat_qc = build_qc(final, duplicates)
    data_dictionary = build_data_dictionary()

    final.to_csv(
        OUTDIR / "combined_mouse_only_full_motif_id_level_enrichment.tsv",
        sep="\t",
        index=False,
    )
    final.to_csv(
        OUTDIR / "combined_mouse_only_full_motif_id_level_enrichment.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    qc.to_csv(
        OUTDIR / "combined_mouse_only_full_motif_id_level_enrichment.qc.tsv",
        sep="\t",
        index=False,
    )
    stat_qc.to_csv(OUTDIR / "motif_level_stat_field_qc.tsv", sep="\t", index=False)
    duplicates.to_csv(OUTDIR / "duplicate_motif_test_qc.tsv", sep="\t", index=False)
    summary.to_csv(OUTDIR / "summary_by_contrast.tsv", sep="\t", index=False)
    data_dictionary.to_csv(OUTDIR / "data_dictionary.tsv", sep="\t", index=False)
    whitelist.to_csv(OUTDIR / "mouse_motif_whitelist_for_table.tsv", sep="\t", index=False)

    readme_sheet = pd.DataFrame({"README": build_readme(qc, stat_qc, True).splitlines()})
    write_minimal_xlsx(
        OUTDIR / "Supplementary_Table_Sx_mouse_specific_motif_level_results.xlsx",
        {
            "README": readme_sheet,
            "full_motif_level_results": final,
            "mouse_motif_whitelist": whitelist,
            "summary_by_contrast": summary,
            "data_dictionary": data_dictionary,
            "QC": qc,
            "stat_field_QC": stat_qc,
            "duplicate_QC": duplicates,
        },
    )
    (OUTDIR / "README_Supplementary_Table_Sx.md").write_text(
        build_readme(qc, stat_qc, True) + "\n"
    )
    shutil.copy2(Path(__file__), OUTDIR / "generate_supplementary_table_sx.py")

    q = qc.iloc[0]
    s = stat_qc.iloc[0]
    print("Input files used:")
    for _, path in INPUT_SPECS:
        print(f"- {path}")
    print("Output directory:")
    print(f"- {OUTDIR}")
    print("QC summary:")
    print(f"- n_rows_full_motif_table: {q['n_rows_full_motif_table']}")
    print(f"- n_unique_event_type: {q['n_unique_event_type']}")
    print(f"- n_unique_contrast_id: {q['n_unique_contrast_id']}")
    print(f"- n_non_mouse_or_unmatched_rows: {q['n_non_mouse_or_unmatched_rows']}")
    print(f"- n_duplicate_motif_tests: {q['n_duplicate_motif_tests']}")
    print(f"- n_odds_ratio_fisher_NA: {s['n_odds_ratio_fisher_NA']}")
    print(f"- n_p_value_fisher_NA: {s['n_p_value_fisher_NA']}")
    print(f"- n_positive_region_definition_NA: {q['n_positive_region_definition_NA']}")
    print(f"- n_background_region_definition_NA: {q['n_background_region_definition_NA']}")
    print("Final files:")
    for name in [
        "combined_mouse_only_full_motif_id_level_enrichment.tsv",
        "combined_mouse_only_full_motif_id_level_enrichment.tsv.gz",
        "Supplementary_Table_Sx_mouse_specific_motif_level_results.xlsx",
        "README_Supplementary_Table_Sx.md",
    ]:
        print(f"- {name}")


if __name__ == "__main__":
    main()
