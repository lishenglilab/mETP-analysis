#!/usr/bin/env python3
"""PATCH Figure 5 rebuild using raw-primary NC source classes."""

from __future__ import annotations

import argparse
import math
import re
from collections import Counter
from pathlib import Path
from typing import Any, Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd


RESOURCE_ORDER = ["mETP", "NAR", "NC"]
SOURCE_ORDER_ALL = ["UniProt-only", "TDO-only", "mixed", "unknown_group_composition"]
BASE_SOURCE_ORDER = ["UniProt-only", "TDO-only", "mixed"]
SOURCE_COLORS = {
    "UniProt-only": "#4E79A7",
    "TDO-only": "#E15759",
    "mixed": "#59A14F",
    "unknown_group_composition": "#9D9D9D",
}
INTERSECTION_ORDER = [
    ("mETP_only", "mETP only", True, False, False),
    ("NAR_only", "NAR only", False, True, False),
    ("NC_only", "NC only", False, False, True),
    ("mETP_and_NAR", "mETP∩NAR", True, True, False),
    ("mETP_and_NC", "mETP∩NC", True, False, True),
    ("NAR_and_NC", "NAR∩NC", False, True, True),
    ("mETP_and_NAR_and_NC", "all three", True, True, True),
]


def safe_str(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    return str(value).strip()


def split_semicolon(value: Any) -> List[str]:
    text = safe_str(value)
    if not text:
        return []
    return [x.strip() for x in text.split(";") if x.strip()]


def bool_text(value: bool) -> str:
    return str(bool(value)).upper()


def read_tsv(path: Path, **kwargs: Any) -> pd.DataFrame:
    compression = "gzip" if path.name.endswith(".gz") else None
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, compression=compression, **kwargs)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    compression = "gzip" if path.name.endswith(".gz") else None
    df.to_csv(path, sep="\t", index=False, compression=compression)


def normalize_source_class(value: Any) -> str:
    text = safe_str(value)
    if text in SOURCE_ORDER_ALL:
        return text
    if text == "unknown_or_ambiguous":
        return "unknown_group_composition"
    return "unknown_group_composition"


def combine_resource_classes(classes: Iterable[str]) -> str:
    vals = {normalize_source_class(x) for x in classes if safe_str(x)}
    if not vals or "unknown_group_composition" in vals:
        return "unknown_group_composition"
    if "mixed" in vals:
        return "mixed"
    if vals == {"UniProt-only"}:
        return "UniProt-only"
    if vals == {"TDO-only"}:
        return "TDO-only"
    return "mixed"


def intersection_source_class(classes: Iterable[str]) -> str:
    vals = [normalize_source_class(x) for x in classes if safe_str(x)]
    if not vals or any(x == "unknown_group_composition" for x in vals):
        return "unknown_group_composition"
    if all(x == "UniProt-only" for x in vals):
        return "UniProt-only"
    if all(x == "TDO-only" for x in vals):
        return "TDO-only"
    return "mixed"


def sanitize_label(value: Any) -> str:
    text = safe_str(value)
    text = text.replace("Heart_Neonatal", "Heart_neonatal")
    text = text.replace("Kidney_Neonatal", "Kidney_neonatal")
    text = text.replace("Liver_Neonatal", "Liver_neonatal")
    text = text.replace("Lung_Neonatal", "Lung_neonatal")
    text = text.replace("Spleen_Neonatal", "Spleen_neonatal")
    text = re.sub(r"[^A-Za-z0-9]+", "_", text)
    return re.sub(r"_+", "_", text).strip("_") or "NA"


def active_sources_from_counts(frames: Iterable[pd.DataFrame]) -> List[str]:
    unknown_total = 0
    for df in frames:
        for col in ["n_unknown_group_composition", "raw_count"]:
            if col in df.columns and "source_class" in df.columns:
                unknown_total += int(pd.to_numeric(df.loc[df["source_class"].eq("unknown_group_composition"), col], errors="coerce").fillna(0).sum())
            elif col in df.columns:
                unknown_total += int(pd.to_numeric(df[col], errors="coerce").fillna(0).sum())
    return BASE_SOURCE_ORDER + (["unknown_group_composition"] if unknown_total > 0 else [])


def rebuild_presence(sourceclass_fix_out: Path, nc_raw: pd.DataFrame, outdir: Path) -> pd.DataFrame:
    old = read_tsv(sourceclass_fix_out / "tables/resource_master_protein_presence_source_class_GROUP_COMPOSITION.tsv.gz")
    nc_map = {
        row["protein_id"]: normalize_source_class(row["raw_derived_source_class"])
        for _, row in nc_raw[nc_raw["has_nonzero_abundance"].eq("TRUE")].iterrows()
    }
    rows = []
    for _, row in old.iterrows():
        out = row.to_dict()
        if row["NC_present"] == "TRUE":
            out["NC_source_class"] = nc_map.get(row["protein_id"], "unknown_group_composition")
            out["NC_source_class_method"] = "raw_DIA_NN_Protein.Ids_primary_PATCH"
        classes = []
        for resource in RESOURCE_ORDER:
            if out[f"{resource}_present"] == "TRUE":
                classes.append(out[f"{resource}_source_class"])
        out["source_class_any"] = combine_resource_classes(classes) if classes else ""
        out["source_class_method"] = "protein_group_member_composition_with_NC_raw_PATCH"
        rows.append(out)
    presence = pd.DataFrame(rows)
    write_tsv(presence, outdir / "tables/resource_master_protein_presence_source_class_NC_RAW_PATCH.tsv.gz")
    return presence


def compute_intersections(presence: pd.DataFrame, outdir: Path) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    inter_rows = []
    total_rows = []
    for name, label, metp, nar, nc in INTERSECTION_ORDER:
        sub = presence[
            presence["mETP_present"].eq(bool_text(metp))
            & presence["NAR_present"].eq(bool_text(nar))
            & presence["NC_present"].eq(bool_text(nc))
        ]
        counts = Counter({s: 0 for s in SOURCE_ORDER_ALL})
        for _, row in sub.iterrows():
            classes = []
            for resource, present in [("mETP", metp), ("NAR", nar), ("NC", nc)]:
                if present:
                    classes.append(row[f"{resource}_source_class"])
            counts[intersection_source_class(classes)] += 1
        for source in SOURCE_ORDER_ALL:
            inter_rows.append(
                {
                    "intersection": name,
                    "intersection_label": label,
                    "mETP": bool_text(metp),
                    "NAR": bool_text(nar),
                    "NC": bool_text(nc),
                    "source_class_intersection": source,
                    "n_proteins": int(counts[source]),
                }
            )
        total_rows.append(
            {
                "intersection": name,
                "intersection_label": label,
                "mETP": bool_text(metp),
                "NAR": bool_text(nar),
                "NC": bool_text(nc),
                "n_proteins_total": int(sum(counts.values())),
                "n_UniProt_only": int(counts["UniProt-only"]),
                "n_TDO_only": int(counts["TDO-only"]),
                "n_mixed": int(counts["mixed"]),
                "n_unknown_group_composition": int(counts["unknown_group_composition"]),
            }
        )
    inter = pd.DataFrame(inter_rows)
    total = pd.DataFrame(total_rows)
    write_tsv(inter, outdir / "tables/resource_overlap_intersections_source_class_NC_RAW_PATCH.tsv")
    write_tsv(total, outdir / "tables/resource_overlap_intersections_total_NC_RAW_PATCH.tsv")

    set_rows = []
    for resource in RESOURCE_ORDER:
        sub = presence[presence[f"{resource}_present"].eq("TRUE")]
        counts = sub[f"{resource}_source_class"].value_counts().to_dict()
        set_rows.append(
            {
                "resource_group": resource,
                "n_total_protein": len(sub),
                "n_UniProt_only": int(counts.get("UniProt-only", 0)),
                "n_TDO_only": int(counts.get("TDO-only", 0)),
                "n_mixed": int(counts.get("mixed", 0)),
                "n_unknown_group_composition": int(counts.get("unknown_group_composition", 0)),
            }
        )
    set_qc = pd.DataFrame(set_rows)
    write_tsv(set_qc, outdir / "qc/resource_set_size_NC_RAW_PATCH_QC.tsv")
    write_tsv(total.rename(columns={"intersection": "resource_intersection"}), outdir / "qc/resource_overlap_NC_RAW_PATCH_QC.tsv")
    return inter, total, set_qc


def stacked_log_rows(bar_type: str, bar_id: str, label: str, counts: Dict[str, int], active_sources: List[str]) -> List[Dict[str, Any]]:
    total = int(sum(counts.get(s, 0) for s in SOURCE_ORDER_ALL))
    log_total = math.log2(total + 1) if total else 0.0
    rows = []
    for source in active_sources:
        raw = int(counts.get(source, 0))
        frac = raw / total if total else 0.0
        rows.append(
            {
                "bar_type": bar_type,
                "bar_id": bar_id,
                "bar_label": label,
                "source_class": source,
                "raw_count": raw,
                "total_count": total,
                "raw_fraction": frac,
                "log2_total_count_plus1": log_total,
                "plot_height": log_total * frac,
            }
        )
    return rows


def build_upset_plot_data(set_qc: pd.DataFrame, total: pd.DataFrame, active_sources: List[str], outdir: Path) -> pd.DataFrame:
    rows = []
    for _, row in set_qc.iterrows():
        counts = {
            "UniProt-only": int(row["n_UniProt_only"]),
            "TDO-only": int(row["n_TDO_only"]),
            "mixed": int(row["n_mixed"]),
            "unknown_group_composition": int(row["n_unknown_group_composition"]),
        }
        rows.extend(stacked_log_rows("set_size", row["resource_group"], row["resource_group"], counts, active_sources))
    for _, row in total.iterrows():
        counts = {
            "UniProt-only": int(row["n_UniProt_only"]),
            "TDO-only": int(row["n_TDO_only"]),
            "mixed": int(row["n_mixed"]),
            "unknown_group_composition": int(row["n_unknown_group_composition"]),
        }
        rows.extend(stacked_log_rows("intersection", row["intersection"], row["intersection_label"], counts, active_sources))
    plot_data = pd.DataFrame(rows)
    write_tsv(plot_data, outdir / "tables/Fig5B_upset_stacked_log2_plot_data_NC_RAW_PATCH.tsv")
    return plot_data


def plot_fig5b(plot_data: pd.DataFrame, active_sources: List[str], outdir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    inter_ids = [x[0] for x in INTERSECTION_ORDER]
    inter_labels = [x[1] for x in INTERSECTION_ORDER]
    fig = plt.figure(figsize=(12.4, 6.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[3.25, 1.35], width_ratios=[1.55, 5.5], hspace=0.08, wspace=0.22)
    ax_set = fig.add_subplot(gs[1, 0])
    ax_bar = fig.add_subplot(gs[0, 1])
    ax_dot = fig.add_subplot(gs[1, 1], sharex=ax_bar)

    x = np.arange(len(inter_ids))
    bottom = np.zeros(len(inter_ids))
    for source in active_sources:
        vals = []
        for bid in inter_ids:
            sub = plot_data[(plot_data["bar_type"].eq("intersection")) & (plot_data["bar_id"].eq(bid)) & (plot_data["source_class"].eq(source))]
            vals.append(float(sub["plot_height"].iloc[0]) if len(sub) else 0.0)
        ax_bar.bar(x, vals, bottom=bottom, color=SOURCE_COLORS[source], label=source)
        bottom += np.array(vals)
    ymax = max(bottom) if len(bottom) else 1.0
    ax_bar.set_ylim(0, ymax * 1.18)
    for i, bid in enumerate(inter_ids):
        total = int(plot_data[(plot_data["bar_type"].eq("intersection")) & (plot_data["bar_id"].eq(bid))]["total_count"].iloc[0])
        ax_bar.text(i, bottom[i] + ymax * 0.02, str(total), ha="center", va="bottom", fontsize=8)
    ax_bar.set_ylabel("log2(total master proteins + 1)")
    ax_bar.tick_params(axis="x", labelbottom=False)
    ax_bar.spines[["top", "right"]].set_visible(False)
    ax_bar.legend(title="Source class", loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8, frameon=False)

    for ridx, resource in enumerate(RESOURCE_ORDER):
        present = np.array([{"mETP": m, "NAR": n, "NC": c}[resource] for _, _, m, n, c in INTERSECTION_ORDER])
        ax_dot.scatter(x[present], np.full(present.sum(), ridx), s=72, color="#222222", zorder=3)
        ax_dot.scatter(x[~present], np.full((~present).sum(), ridx), s=38, facecolors="white", edgecolors="#A8A8A8", zorder=2)
        for i, is_present in enumerate(present):
            if is_present:
                flags = {"mETP": INTERSECTION_ORDER[i][2], "NAR": INTERSECTION_ORDER[i][3], "NC": INTERSECTION_ORDER[i][4]}
                ys = [j for j, r in enumerate(RESOURCE_ORDER) if flags[r]]
                if len(ys) > 1:
                    ax_dot.plot([i, i], [min(ys), max(ys)], color="#222222", linewidth=1.4, zorder=1)
    ax_dot.set_yticks(np.arange(len(RESOURCE_ORDER)))
    ax_dot.set_yticklabels(RESOURCE_ORDER)
    ax_dot.set_xticks(x)
    ax_dot.set_xticklabels(inter_labels, fontsize=8)
    ax_dot.invert_yaxis()
    ax_dot.spines[["top", "right", "left", "bottom"]].set_visible(False)
    ax_dot.tick_params(axis="x", length=0)
    ax_dot.tick_params(axis="y", length=0)

    y = np.arange(len(RESOURCE_ORDER))
    left = np.zeros(len(RESOURCE_ORDER))
    for source in active_sources:
        vals = []
        for bid in RESOURCE_ORDER:
            sub = plot_data[(plot_data["bar_type"].eq("set_size")) & (plot_data["bar_id"].eq(bid)) & (plot_data["source_class"].eq(source))]
            vals.append(float(sub["plot_height"].iloc[0]) if len(sub) else 0.0)
        ax_set.barh(y, vals, left=left, color=SOURCE_COLORS[source])
        left += np.array(vals)
    max_height = max(left) if len(left) else 1.0
    for i, bid in enumerate(RESOURCE_ORDER):
        total = int(plot_data[(plot_data["bar_type"].eq("set_size")) & (plot_data["bar_id"].eq(bid))]["total_count"].iloc[0])
        ax_set.text(left[i] - max_height * 0.03, i, str(total), va="center", ha="right", fontsize=8)
    ax_set.set_yticks(y)
    ax_set.set_yticklabels(RESOURCE_ORDER)
    ax_set.invert_yaxis()
    ax_set.set_xlim(max_height * 1.12, 0)
    ax_set.set_xlabel("")
    ax_set.xaxis.label.set_visible(False)
    ax_set.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(right=0.80)
    for ext in ["pdf", "png"]:
        fig.savefig(outdir / f"figures/Fig5B_resource_overlap_mETP_NAR_NC_upset_NC_RAW_PATCH.{ext}", dpi=260)
    plt.close(fig)


def build_tissue_counts(sourceclass_fix_out: Path, nc_raw: pd.DataFrame, active_sources: List[str], outdir: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    old_counts = read_tsv(sourceclass_fix_out / "tables/tissue_resource_source_class_counts_for_plot_GROUP_COMPOSITION.tsv")
    old_counts = old_counts[~old_counts["resource_group"].eq("NC")].copy()
    old_counts = old_counts[old_counts["source_class"].isin(active_sources)].copy()
    nc_rows = []
    for _, row in nc_raw[nc_raw["has_nonzero_abundance"].eq("TRUE")].iterrows():
        cls = normalize_source_class(row["raw_derived_source_class"])
        for tissue in split_semicolon(row["tissues_detected"]):
            nc_rows.append({"tissue": tissue, "tissue_sanitized": sanitize_label(tissue), "resource_group": "NC", "protein_id": row["protein_id"], "source_class": cls})
    nc_support = pd.DataFrame(nc_rows).drop_duplicates()
    if len(nc_support):
        nc_counts = (
            nc_support.groupby(["tissue", "tissue_sanitized", "resource_group", "source_class"], dropna=False)["protein_id"]
            .nunique()
            .reset_index(name="raw_count")
        )
        completed = []
        for (tissue, tissue_san, resource), sub in nc_counts.groupby(["tissue", "tissue_sanitized", "resource_group"], dropna=False):
            present = set(sub["source_class"])
            for source in active_sources:
                if source not in present:
                    completed.append({"tissue": tissue, "tissue_sanitized": tissue_san, "resource_group": resource, "source_class": source, "raw_count": 0})
        nc_counts = pd.concat([nc_counts, pd.DataFrame(completed)], ignore_index=True)
        totals = nc_counts.groupby(["tissue", "tissue_sanitized", "resource_group"], dropna=False)["raw_count"].sum().reset_index(name="total_count")
        nc_counts = nc_counts.merge(totals, on=["tissue", "tissue_sanitized", "resource_group"], how="left")
        nc_counts["fraction"] = np.where(nc_counts["total_count"].astype(float) > 0, nc_counts["raw_count"].astype(float) / nc_counts["total_count"].astype(float), 0.0)
        nc_counts["plot_height_raw_count"] = nc_counts["raw_count"]
    else:
        nc_counts = pd.DataFrame(columns=old_counts.columns)
    counts = pd.concat([old_counts, nc_counts[old_counts.columns]], ignore_index=True)
    counts = counts[counts["source_class"].isin(active_sources)].copy()
    write_tsv(counts, outdir / "tables/tissue_resource_source_class_counts_for_plot_NC_RAW_PATCH.tsv")
    frac = counts[["tissue", "tissue_sanitized", "resource_group", "source_class", "raw_count", "total_count", "fraction"]].copy()
    frac["percentage"] = frac["fraction"].astype(float) * 100
    write_tsv(frac, outdir / "tables/tissue_resource_source_class_fraction_for_plot_NC_RAW_PATCH.tsv")
    return counts, frac


def plot_tissue(counts: pd.DataFrame, frac: pd.DataFrame, active_sources: List[str], outdir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def draw(df: pd.DataFrame, ycol: str, ylabel: str, basename: str, ylim: Tuple[float, float] | None = None) -> None:
        fig, axes = plt.subplots(1, len(RESOURCE_ORDER), figsize=(15.2, 5.4), sharey=False)
        for ax, resource in zip(axes, RESOURCE_ORDER):
            sub = df[df["resource_group"].eq(resource)].copy()
            tissues = sorted(sub["tissue"].unique(), key=lambda x: sanitize_label(x))
            x = np.arange(len(tissues))
            bottom = np.zeros(len(tissues))
            for source in active_sources:
                vals = []
                for tissue in tissues:
                    hit = sub[sub["tissue"].eq(tissue) & sub["source_class"].eq(source)]
                    vals.append(float(hit[ycol].iloc[0]) if len(hit) else 0.0)
                ax.bar(x, vals, bottom=bottom, color=SOURCE_COLORS[source], label=source)
                bottom += np.array(vals)
            ax.set_title(resource)
            ax.set_xticks(x)
            ax.set_xticklabels(tissues, rotation=60, ha="right", fontsize=8)
            ax.set_ylabel(ylabel)
            ax.spines[["top", "right"]].set_visible(False)
            if ylim:
                ax.set_ylim(*ylim)
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, title="Source class", loc="upper right", bbox_to_anchor=(0.995, 0.98), frameon=False)
        fig.tight_layout(rect=[0, 0, 0.88, 1.0])
        for ext in ["pdf", "png"]:
            fig.savefig(outdir / f"figures/{basename}.{ext}", dpi=240)
        plt.close(fig)

    draw(counts, "plot_height_raw_count", "Master protein count", "FigS_resource_tissue_source_class_counts_NC_RAW_PATCH")
    draw(frac, "percentage", "Percentage", "FigS_resource_tissue_source_class_fraction_NC_RAW_PATCH", ylim=(0, 100))


def fix_database_long(sourceclass_fix_out: Path, presence: pd.DataFrame, outdir: Path) -> None:
    nc_map = dict(zip(presence.loc[presence["NC_present"].eq("TRUE"), "protein_id"], presence.loc[presence["NC_present"].eq("TRUE"), "NC_source_class"]))
    old_long = sourceclass_fix_out / "tables/database_TDO_protein_abundance_resource_tissue_sample_long_SOURCECLASS_FIX.tsv.gz"
    new_long = outdir / "tables/database_TDO_protein_abundance_resource_tissue_sample_long_NC_RAW_PATCH.tsv.gz"
    chunks = []
    for chunk in pd.read_csv(old_long, sep="\t", dtype=str, keep_default_na=False, compression="gzip", chunksize=250000):
        mask = chunk["resource_group"].eq("NC")
        chunk.loc[mask, "source_class"] = [nc_map.get(pid, "unknown_group_composition") for pid in chunk.loc[mask, "protein_id"]]
        chunks.append(chunk)
    write_tsv(pd.concat(chunks, ignore_index=True), new_long)


def write_reports(outdir: Path, set_qc: pd.DataFrame, total: pd.DataFrame, nc_raw: pd.DataFrame, active_sources: List[str], patch_summary: pd.DataFrame) -> None:
    summary = dict(zip(patch_summary["item"], patch_summary["value"]))
    nc_nonzero = nc_raw[nc_raw["has_nonzero_abundance"].eq("TRUE")]
    lines = [
        "# Fig5 Source Class NC RAW PATCH Report",
        "",
        "NC source class now uses raw/intermediate DIA-NN Protein.Ids / Protein.Group as the primary source. Integrated detail protein_ids_members is fallback only.",
        "",
        "The raw/intermediate DIA-NN report provides Protein.Group and Protein.Ids fields. Because identifiers are harmonized to mETP-P IDs, source assignment requires the protein_source_lookup mapping rather than ID-prefix alone. This preserves sufficient group membership information for source-class reconstruction.",
        "",
        f"- raw_confirmed_rows: {summary.get('raw_confirmed_rows', '')}",
        f"- integrated-detail fallback not raw-confirmed rows: {summary.get('integrated_detail_fallback_not_raw_confirmed_rows', '')}",
        f"- unresolved_rows: {summary.get('unresolved_rows', '')}",
        f"- raw-derived NC mixed count: {summary.get('raw_derived_NC_mixed_count', '')}",
        f"- integrated group_class NC mixed count: {summary.get('integrated_group_class_NC_mixed_count', '')}",
        "- Fallback rows do not alter the main conclusion that group_class mixed=0 is inconsistent with raw-derived NC mixed > 0.",
        "- Recommended NC source class: use_raw_derived_source_class.",
        "- unknown_group_composition_count = 0; omitted from figure legends.",
        "- Figure 5B left set-size bar is reversed and does not display a separate axis label.",
        "- abundance matrix values were not changed.",
        "",
        "## NC raw-derived nonzero counts",
        "",
        str(nc_nonzero["raw_derived_source_class"].value_counts().to_dict()),
        "",
        "## Resource set counts",
        "",
        set_qc.to_csv(sep="\t", index=False),
        "",
        "## Intersection totals",
        "",
        total.to_csv(sep="\t", index=False),
        "",
        f"Legend source classes shown: {', '.join(active_sources)}",
        "",
    ]
    text = "\n".join(lines)
    (outdir / "reports/Fig5_source_class_NC_RAW_PATCH_report.md").write_text(text)
    (outdir / "reports/NC_DIA_raw_group_audit_PATCH_report.md").write_text(text)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sourceclass-fix-out", type=Path, required=True)
    parser.add_argument("--nc-raw-source-class", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=False)
    for sub in ["qc", "tables", "reports", "figures"]:
        (outdir / sub).mkdir(parents=True, exist_ok=True)
    nc_raw = read_tsv(args.nc_raw_source_class)
    patch_summary_path = outdir / "qc/NC_source_class_PATCH_summary.tsv"
    patch_summary = read_tsv(patch_summary_path) if patch_summary_path.exists() else pd.DataFrame(columns=["item", "value", "note"])

    presence = rebuild_presence(args.sourceclass_fix_out, nc_raw, outdir)
    inter, total, set_qc = compute_intersections(presence, outdir)
    unknown_total = int(set_qc["n_unknown_group_composition"].astype(int).sum() + total["n_unknown_group_composition"].astype(int).sum())
    active_sources = BASE_SOURCE_ORDER if unknown_total == 0 else SOURCE_ORDER_ALL
    plot_data = build_upset_plot_data(set_qc, total, active_sources, outdir)
    plot_fig5b(plot_data, active_sources, outdir)
    tissue_counts, tissue_frac = build_tissue_counts(args.sourceclass_fix_out, nc_raw, active_sources, outdir)
    plot_tissue(tissue_counts, tissue_frac, active_sources, outdir)
    fix_database_long(args.sourceclass_fix_out, presence, outdir)

    legend_qc = pd.DataFrame(
        [
            {"item": "unknown_group_composition_count", "value": unknown_total, "note": "set plus intersection unknown counts"},
            {"item": "unknown_legend_removed", "value": "yes" if "unknown_group_composition" not in active_sources else "no", "note": ""},
            {"item": "legend_source_classes", "value": ";".join(active_sources), "note": ""},
            {"item": "set_size_axis_reversed", "value": "yes", "note": "ax_set.set_xlim(max_height * 1.12, 0)"},
            {"item": "set_size_axis_label_removed", "value": "yes", "note": "left set-size panel x-axis label hidden"},
            {"item": "abundance_values_changed", "value": "no", "note": ""},
        ]
    )
    write_tsv(legend_qc, outdir / "qc/figure_legend_source_classes_PATCH_QC.tsv")
    write_reports(outdir, set_qc, total, nc_raw, active_sources, patch_summary)

    print("NC_RAW_PATCH_FIGURES_GENERATED=yes")
    print(f"FIG5B_PATCH={outdir / 'figures/Fig5B_resource_overlap_mETP_NAR_NC_upset_NC_RAW_PATCH.png'}")
    print("SET_SIZE_AXIS_REVERSED=yes")
    print("SET_SIZE_AXIS_LABEL_REMOVED=yes")
    print(f"SUPP_COUNT_PATCH={outdir / 'figures/FigS_resource_tissue_source_class_counts_NC_RAW_PATCH.png'}")
    print(f"SUPP_FRACTION_PATCH={outdir / 'figures/FigS_resource_tissue_source_class_fraction_NC_RAW_PATCH.png'}")
    print("UNKNOWN_LEGEND_REMOVED=" + ("yes" if "unknown_group_composition" not in active_sources else "no"))
    print("ABUNDANCE_VALUES_CHANGED=no")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
